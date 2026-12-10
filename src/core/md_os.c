#include <core/md_os.h>

#include <core/md_path.h>
#include <core/md_file.h>
#include <core/md_format.h>
#include <core/md_common.h>
#include <core/md_platform.h>
#include <core/md_log.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>

#include <stdio.h>
#include <stdarg.h>
#include <time.h>

#define MD_MAX_PATH 4096

#if MD_PLATFORM_WINDOWS

#ifndef VC_EXTRALEAN
#define VC_EXTRALEAN 1
#endif

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN 1
#endif

#include <Windows.h>
#include <Shlwapi.h>
#include <ShlObj.h>
#include <direct.h>
#include <locale.h>

// If we need to explicitly link against some lib
#pragma comment(lib, "User32.lib")
#pragma comment(lib, "Shlwapi.lib")

typedef LONG NTSTATUS;

typedef NTSTATUS (NTAPI *_NtQuerySemaphore)(
    HANDLE SemaphoreHandle, 
    DWORD SemaphoreInformationClass, /* Would be SEMAPHORE_INFORMATION_CLASS */
    PVOID SemaphoreInformation,      /* but this is to much to dump here     */
    ULONG SemaphoreInformationLength, 
    PULONG ReturnLength OPTIONAL
    ); 

typedef struct _SEMAPHORE_BASIC_INFORMATION {   
    ULONG CurrentCount; 
    ULONG MaximumCount;
} SEMAPHORE_BASIC_INFORMATION;

MD_STATIC_ASSERT(sizeof(CRITICAL_SECTION) <= sizeof(md_mutex_t), "Win32 CRITICAL_SECTION does not fit into md_mutex_t!");

#elif MD_PLATFORM_UNIX

#include <time.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/mman.h>
#include <sys/types.h>
#include <pthread.h>
#include <pwd.h>
#include <locale.h>

#endif

#if MD_PLATFORM_LINUX
#include <semaphore.h>
MD_STATIC_ASSERT(sizeof(sem_t) <= sizeof(md_semaphore_t), "Linux sem_t does not fit into md_semaphore_t!");
#endif

#if MD_PLATFORM_OSX
#include <limits.h>
#include <sys/param.h>
#include <sys/sysctl.h>
#include <mach/mach_init.h>
#include <mach/task.h>
#include <mach/semaphore.h>
#include <mach-o/dyld.h>
#include <xlocale.h>

MD_STATIC_ASSERT(sizeof(semaphore_t) <= sizeof(md_semaphore_t), "MacOS semaphore_t does not fit into md_semaphore_t!");
#endif

#include <string.h>
#include <stdlib.h>   // getenv, setenv, unsetenv, _putenv_s

#define SZBUF_FROM_STR(buf, str) strncpy(buf, str.ptr, MD_MIN(sizeof(buf)-1, str.len))

#if MD_PLATFORM_WINDOWS
// https://docs.microsoft.com/en-us/windows/win32/debug/retrieving-the-last-error-code
static void print_windows_error(void) {
    LPVOID msg_buf = 0;
    DWORD err_code = GetLastError();

    FormatMessage(
        FORMAT_MESSAGE_ALLOCATE_BUFFER |
        FORMAT_MESSAGE_FROM_SYSTEM |
        FORMAT_MESSAGE_IGNORE_INSERTS,
        NULL,
        err_code,
        MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT),
        (LPTSTR)&msg_buf,
        0, NULL);

    MD_LOG_ERROR("Error code (%d): %s", err_code, msg_buf);
    LocalFree(msg_buf);
}
#endif

#if MD_PLATFORM_WINDOWS
// The Win32 path API comes in an ANSI and a wide flavour. mdlib treats md_str_t as UTF-8
// everywhere, and the ANSI flavour would reinterpret every non-ASCII byte in the process
// code page (and cap paths at MAX_PATH), so the path layer speaks UTF-16 exclusively,
// just like the file layer further down.
static bool utf8_to_utf16_path(wchar_t* dst, size_t cap, md_str_t src) {
    MD_ASSERT(dst);
    MD_ASSERT(cap > 0);

    if (!src.ptr || src.len == 0) {
        return false;
    }

    const int len = MultiByteToWideChar(CP_UTF8, 0, src.ptr, (int)src.len, dst, (int)cap);
    if (len <= 0 || len >= (int)cap) {
        return false;
    }

    dst[len] = L'\0';
    return true;
}

static size_t utf16_to_utf8_path(char* dst, size_t cap, const wchar_t* src, int src_len) {
    MD_ASSERT(dst);
    MD_ASSERT(cap > 0);

    if (!src || src_len <= 0) {
        return 0;
    }

    const int len = WideCharToMultiByte(CP_UTF8, 0, src, src_len, dst, (int)cap, NULL, NULL);
    if (len <= 0 || len >= (int)cap) {
        return 0;
    }

    dst[len] = '\0';
    return (size_t)len;
}
#endif

// Paths are resolved into a single canonical representation which both platforms share:
// absolute, '/' as separator, no '.' or '..' components and a trailing '/' if the path
// denotes a directory. Everything below operates on that form, which is what keeps the
// two backends in agreement.

// Length of the leading part of an absolute path which cannot be expressed relative to
// anything else: '/' on unix, 'X:/' or '//server/share/' on windows.
static size_t path_root_len(md_str_t path) {
#if MD_PLATFORM_WINDOWS
    if (path.len >= 2 && path.ptr[0] == '/' && path.ptr[1] == '/') {
        // UNC path: //server/share/
        size_t loc = 2;
        int num_sep = 0;
        while (loc < path.len && num_sep < 2) {
            if (path.ptr[loc] == '/') {
                num_sep += 1;
            }
            loc += 1;
        }
        return (num_sep == 2) ? loc : path.len;
    }
    if (path.len >= 3 && md_ascii_is_alpha(path.ptr[0]) && path.ptr[1] == ':' && path.ptr[2] == '/') {
        return 3;
    }
    return 0;
#else
    return (path.len >= 1 && path.ptr[0] == '/') ? 1 : 0;
#endif
}

static bool path_char_equal(char a, char b) {
#if MD_PLATFORM_WINDOWS
    // Windows paths are case insensitive. Only ASCII is folded here, which is enough to
    // keep the result correct: a missed match merely yields a longer relative path.
    return md_ascii_to_lower(a) == md_ascii_to_lower(b);
#else
    return a == b;
#endif
}

// Length of the longest common prefix of a and b which ends on a folder boundary.
// Whole components are compared: '/data/foo/' and '/data/foobar/' share '/data/', not
// '/data/foo'.
static size_t common_folder_len(md_str_t a, md_str_t b) {
    const size_t len = MD_MIN(a.len, b.len);
    size_t common = 0;
    for (size_t i = 0; i < len; ++i) {
        if (!path_char_equal(a.ptr[i], b.ptr[i])) {
            break;
        }
        if (a.ptr[i] == '/') {
            common = i + 1;
        }
    }
    return common;
}

#if MD_PLATFORM_UNIX
// Resolves '.' and '..' components and collapses repeated separators, purely lexically.
// A trailing separator is preserved. Returns the new length.
static size_t normalize_path(char* buf, size_t cap, size_t len) {
    MD_ASSERT(buf);
    MD_ASSERT(len < cap);
    (void)cap;

    const size_t root = path_root_len((md_str_t){buf, len});
    const bool trailing_sep = (len > 0 && buf[len - 1] == '/');

    size_t w = root;
    size_t r = root;

    while (r < len) {
        size_t e = r;
        while (e < len && buf[e] != '/') {
            e += 1;
        }
        const size_t comp_len = e - r;

        if (comp_len == 0 || (comp_len == 1 && buf[r] == '.')) {
            // Empty component or '.', drop it
        } else if (comp_len == 2 && buf[r] == '.' && buf[r + 1] == '.') {
            if (w > root) {
                w -= 1; // Skip the trailing separator of the previous component
                while (w > root && buf[w - 1] != '/') {
                    w -= 1;
                }
            }
        } else {
            // The write cursor never overtakes the read cursor, so this stays in bounds
            md_memmove(buf + w, buf + r, comp_len);
            w += comp_len;
            buf[w++] = '/';
        }

        r = (e < len) ? e + 1 : e;
    }

    if (w > root && !trailing_sep) {
        w -= 1;
    }
    buf[w] = '\0';
    return w;
}
#endif

#if MD_PLATFORM_UNIX
// Resolves the longest existing prefix of an absolute, lexically normalized path with
// realpath() and re-attaches the remainder, so that a path pointing at a file which does
// not exist yet still gets the symlinks in its existing part resolved. Returns the new
// length, or len if nothing could be resolved.
static size_t resolve_existing_prefix(char* buf, size_t cap, size_t len) {
    char tmp[MD_MAX_PATH];
    if (len + 1 > sizeof(tmp)) {
        return len;
    }
    md_memcpy(tmp, buf, len);
    tmp[len] = '\0';

    size_t split = len;
    for (;;) {
        const char saved = tmp[split];
        tmp[split] = '\0';
        char* res = realpath(tmp, NULL);
        tmp[split] = saved;

        if (res) {
            const size_t res_len  = strlen(res);
            const size_t tail_len = len - split;
            if (res_len + tail_len + 2 > cap) {
                free(res);
                return len;
            }
            md_memcpy(buf, res, res_len);
            free(res);

            size_t w = res_len;
            if (tail_len) {
                if (w > 0 && buf[w - 1] != '/') {
                    buf[w++] = '/';
                }
                md_memcpy(buf + w, tmp + split, tail_len);
                w += tail_len;
            }
            buf[w] = '\0';
            return w;
        }

        if (split <= 1) {
            return len;
        }
        // Strip the trailing component and try again
        while (split > 1 && tmp[split - 1] == '/') {
            split -= 1;
        }
        while (split > 1 && tmp[split - 1] != '/') {
            split -= 1;
        }
    }
}
#endif

// Resolves path into its canonical form (see above). Returns the number of characters
// written, or 0 on failure. The path does not need to exist.
static size_t fullpath(char* buf, size_t cap, md_str_t path) {
    MD_ASSERT(buf);
    if (cap == 0) {
        return 0;
    }
    buf[0] = '\0';

    if (md_str_empty(path)) {
        return 0;
    }

    size_t len = 0;

#if MD_PLATFORM_WINDOWS
    wchar_t w_path[MD_MAX_PATH];
    wchar_t w_full[MD_MAX_PATH];

    if (!utf8_to_utf16_path(w_path, MD_COUNTOF(w_path), path)) {
        MD_LOG_ERROR("Failed to convert path to UTF-16: '" MD_STR_FMT "'", MD_STR_ARG(path));
        return 0;
    }

    const DWORD w_len = GetFullPathNameW(w_path, (DWORD)MD_COUNTOF(w_full), w_full, NULL);
    if (w_len == 0) {
        print_windows_error();
        return 0;
    }
    if (w_len >= (DWORD)MD_COUNTOF(w_full)) {
        MD_LOG_ERROR("Failed to resolve path, it is too long: '" MD_STR_FMT "'", MD_STR_ARG(path));
        return 0;
    }

    len = utf16_to_utf8_path(buf, cap, w_full, (int)w_len);
    if (len == 0) {
        MD_LOG_ERROR("Failed to convert path to UTF-8: '" MD_STR_FMT "'", MD_STR_ARG(path));
        return 0;
    }
    md_chars_replace(buf, len, '\\', '/');

#elif MD_PLATFORM_UNIX
    char zbuf[MD_MAX_PATH];
    if (md_str_copy_to_char_buf(zbuf, sizeof(zbuf), path) == 0) {
        return 0;
    }

    char* res = realpath(zbuf, NULL);
    if (res) {
        len = strlen(res);
        if (len + 1 > cap) {
            MD_LOG_ERROR("Failed to resolve path, it is too long: '" MD_STR_FMT "'", MD_STR_ARG(path));
            free(res);
            return 0;
        }
        md_memcpy(buf, res, len);
        buf[len] = '\0';
        free(res);
    } else if (errno == ENOENT || errno == ENOTDIR) {
        // realpath() requires every component of the path to exist, GetFullPathName() does
        // not. Fall back to a lexical resolution so that both platforms are able to form a
        // path to a file which has not been created yet.
        int written = 0;
        if (zbuf[0] != '/') {
            char cwd[MD_MAX_PATH];
            const size_t cwd_len = md_path_write_cwd(cwd, sizeof(cwd));
            if (cwd_len == 0) {
                return 0;
            }
            written = md_snprintf(buf, cap, "%.*s/%s", (int)cwd_len, cwd, zbuf);
        } else {
            written = md_snprintf(buf, cap, "%s", zbuf);
        }
        if (written < 0 || (size_t)written >= cap) {
            MD_LOG_ERROR("Failed to resolve path, it is too long: '" MD_STR_FMT "'", MD_STR_ARG(path));
            buf[0] = '\0';
            return 0;
        }
        len = normalize_path(buf, cap, (size_t)written);
        len = resolve_existing_prefix(buf, cap, len);
    } else {
        switch (errno) {
        case EACCES:        MD_LOG_ERROR("Read or search permission was denied for a component of the path prefix."); break;
        case EINVAL:        MD_LOG_ERROR("path is NULL or resolved_path is NULL."); break;
        case EIO:           MD_LOG_ERROR("An I/O error occurred while reading from the filesystem."); break;
        case ELOOP:         MD_LOG_ERROR("Too many symbolic links were encountered in translating the pathname."); break;
        case ENAMETOOLONG:  MD_LOG_ERROR("A component of a pathname exceeded NAME_MAX characters, or an entire pathname exceeded PATH_MAX characters."); break;
        case ENOMEM:        MD_LOG_ERROR("Out of memory."); break;
        default:            MD_LOG_ERROR("Undefined error"); break;
        }
        return 0;
    }
#else
    MD_ASSERT(false);
    return 0;
#endif

    // Directories are given an explicit trailing separator so that they can be told apart
    // from files further down without hitting the filesystem again.
    if (len > 0 && buf[len - 1] != '/' && md_path_is_directory((md_str_t){buf, len})) {
        if (len + 2 > cap) {
            MD_LOG_ERROR("Failed to resolve path, it is too long: '" MD_STR_FMT "'", MD_STR_ARG(path));
            buf[0] = '\0';
            return 0;
        }
        buf[len++] = '/';
        buf[len]   = '\0';
    }

    return len;
}

size_t md_path_write_cwd(char* buf, size_t cap) {
    MD_ASSERT(buf);
    if (cap == 0) {
        return 0;
    }
    buf[0] = '\0';

    size_t len = 0;
#if MD_PLATFORM_WINDOWS
    wchar_t w_buf[MD_MAX_PATH];
    const DWORD w_len = GetCurrentDirectoryW((DWORD)MD_COUNTOF(w_buf), w_buf);
    if (w_len == 0 || w_len >= (DWORD)MD_COUNTOF(w_buf)) {
        MD_LOG_ERROR("Failed to get current working directory");
        return 0;
    }
    len = utf16_to_utf8_path(buf, cap, w_buf, (int)w_len);
    if (len == 0) {
        MD_LOG_ERROR("Failed to get current working directory");
        return 0;
    }
    md_chars_replace(buf, len, '\\', '/');
#elif MD_PLATFORM_UNIX
    if (getcwd(buf, cap) == NULL) {
        MD_LOG_ERROR("Failed to get current working directory");
        return 0;
    }
    len = strnlen(buf, cap);
#else
    MD_ASSERT(false);
#endif
    return len;
}

size_t md_path_write_exe(char* buf, size_t buf_cap) {
    MD_ASSERT(buf);
    if (buf_cap == 0) {
        return 0;
    }
    buf[0] = '\0';

#if MD_PLATFORM_WINDOWS
    wchar_t w_buf[MD_MAX_PATH];
    const DWORD w_len = GetModuleFileNameW(NULL, w_buf, (DWORD)MD_COUNTOF(w_buf));
    if (w_len == 0 || w_len >= (DWORD)MD_COUNTOF(w_buf)) {
        MD_LOG_ERROR("Failed to get path to executable");
        return 0;
    }
    const size_t len = utf16_to_utf8_path(buf, buf_cap, w_buf, (int)w_len);
    if (len > 0) {
        md_chars_replace(buf, len, '\\', '/');
        return len;
    }
#elif MD_PLATFORM_LINUX
    const ssize_t res = readlink("/proc/self/exe", buf, buf_cap - 1);
    if (res != -1) {
        buf[res] = '\0';
        return (size_t)res;
    }
#elif MD_PLATFORM_OSX
    uint32_t buf_cap32 = (uint32_t)buf_cap;
    const int res = _NSGetExecutablePath(buf, &buf_cap32);
    if (res == 0) {
        return strnlen(buf, buf_cap);
    }
#else
    MD_ASSERT(false);
#endif
    MD_LOG_ERROR("Failed to get path to executable");
    return 0;
}

// https://stackoverflow.com/questions/2899013/how-do-i-get-the-application-data-path-in-windows-using-c
// https://stackoverflow.com/questions/2910377/get-home-directory-in-linux
const char* md_os_env_get(const char* name) {
    if (!name || !name[0]) return NULL;
    return getenv(name);
}

bool md_os_env_set(const char* name, const char* value) {
    if (!name || !name[0] || strchr(name, '=')) return false;
#if MD_PLATFORM_WINDOWS
    // _putenv_s removes the variable when given an empty value; an empty value to keep is not representable
    if (value && !value[0]) {
        MD_LOG_ERROR("md_os_env_set: an empty value cannot be set on Windows (it removes '%s')", name);
        return false;
    }
    return _putenv_s(name, value ? value : "") == 0;
#elif MD_PLATFORM_UNIX
    return (value ? setenv(name, value, 1) : unsetenv(name)) == 0;
#else
    (void)value;
    return false;
#endif
}

void* md_os_module_handle(void) {
#if MD_PLATFORM_WINDOWS
    return (void*)GetModuleHandleW(NULL);
#else
    return NULL;
#endif
}

void md_os_handle_close(void* handle) {
#if MD_PLATFORM_WINDOWS
    if (handle) CloseHandle((HANDLE)handle);
#else
    (void)handle;
#endif
}

size_t md_path_write_user_dir(char* buf, size_t buf_cap) {
    MD_ASSERT(buf);
    if (buf_cap == 0) {
        return 0;
    }
    buf[0] = '\0';

#if MD_PLATFORM_WINDOWS
    WCHAR* homedir = NULL;
    HRESULT hres = SHGetKnownFolderPath(&FOLDERID_Profile, 0, NULL, &homedir);
    if (hres != S_OK) {
        MD_LOG_ERROR("Failed to get home directory");
        return 0;
    }
    const size_t len = utf16_to_utf8_path(buf, buf_cap, homedir, (int)wcslen(homedir));
    CoTaskMemFree(homedir);
    if (len == 0) {
        MD_LOG_ERROR("Failed to convert home directory to UTF8");
        return 0;
    }
    md_chars_replace(buf, len, '\\', '/');
    return len;
#elif MD_PLATFORM_UNIX
    const char *homedir = NULL;
    if ((homedir = getenv("HOME")) == NULL) {
        struct passwd* pwd = getpwuid(getuid());
        if (pwd) {
            homedir = pwd->pw_dir;
        }
    }
    if (!homedir) {
        MD_LOG_ERROR("Failed to get home directory");
        return 0;
    }
    const int written = md_snprintf(buf, buf_cap, "%s", homedir);
    if (written < 0 || (size_t)written >= buf_cap) {
        MD_LOG_ERROR("Failed to get home directory, the path is too long");
        buf[0] = '\0';
        return 0;
    }
    return (size_t)written;
#else
    MD_ASSERT(false);
    return 0;
#endif
}

bool md_path_set_cwd(md_str_t path) {
    if (md_str_empty(path)) {
        MD_LOG_ERROR("CWD: The supplied path is empty");
        return false;
    }
#if MD_PLATFORM_WINDOWS
    wchar_t w_path[MD_MAX_PATH];
    if (!utf8_to_utf16_path(w_path, MD_COUNTOF(w_path), path)) {
        MD_LOG_ERROR("CWD: Failed to convert path to UTF-16 '" MD_STR_FMT "'", MD_STR_ARG(path));
        return false;
    }
    if (SetCurrentDirectoryW(w_path)) {
        return true;
    }
    print_windows_error();
#elif MD_PLATFORM_UNIX
    // Ensure zero termination of path
    char buf[MD_MAX_PATH];
    if (md_str_copy_to_char_buf(buf, sizeof(buf), path) == 0) {
        return false;
    }
    if (chdir(buf) == 0) {
        return true;
    }
    switch (errno) {
    case EACCES:        MD_LOG_ERROR("CWD: Permission denied for some component of the path '%.*s'", (int)path.len, path.ptr); break;
    case EFAULT:        MD_LOG_ERROR("CWD: Path points outside of accessible address space '%.*s'", (int)path.len, path.ptr); break;
    case EIO:           MD_LOG_ERROR("CWD: I/O Error '%.*s'", (int)path.len, path.ptr); break;
    case ELOOP:         MD_LOG_ERROR("CWD: Too many symbolic links encountered in resolving path '%.*s'", (int)path.len, path.ptr); break;
    case ENAMETOOLONG:  MD_LOG_ERROR("CWD: Path is too long '%.*s'", (int)path.len, path.ptr); break;
    case ENOENT:        MD_LOG_ERROR("CWD: Path does not exist '%.*s'", (int)path.len, path.ptr); break;
    case ENOMEM:        MD_LOG_ERROR("CWD: Insufficient kernel memory '%.*s'", (int)path.len, path.ptr); break;
    case ENOTDIR:       MD_LOG_ERROR("CWD: Path is not a directory '%.*s'", (int)path.len, path.ptr); break;
    default:            MD_LOG_ERROR("CWD: Undefined error"); break;
    }
#else
    MD_ASSERT(false);
#endif
    return false;
}

size_t md_path_write_canonical(char* buf, size_t cap, md_str_t path) {
    return fullpath(buf, cap, path);
}

md_str_t md_path_make_canonical(md_str_t path, struct md_allocator_i* alloc) {
    MD_ASSERT(alloc);
    char buf[MD_MAX_PATH];
    const size_t len = fullpath(buf, sizeof(buf), path);

    if (len == 0) {
        if (!md_str_empty(path)) {
            MD_LOG_ERROR("Failed to create canonical path from '" MD_STR_FMT "'", MD_STR_ARG(path));
        }
        return (md_str_t){0};
    }

    return md_alloc_str(alloc, md_str_from_cstrn(buf, len));
}

size_t md_path_write_relative(char* out_buf, size_t out_cap, md_str_t from, md_str_t to) {
    MD_ASSERT(out_buf);
    if (out_cap == 0) {
        return 0;
    }
    // The buffer is never left in an undefined state: a failed call used to return the
    // length of whatever happened to be on the caller's stack.
    out_buf[0] = '\0';

    if (md_str_empty(from) || md_str_empty(to)) {
        MD_LOG_ERROR("Failed to extract relative path: one of the supplied paths is empty.");
        return 0;
    }

    char from_buf[MD_MAX_PATH];
    char   to_buf[MD_MAX_PATH];

    // Make 2 canonical paths
    const size_t from_len = fullpath(from_buf, sizeof(from_buf), from);
    const size_t   to_len = fullpath(to_buf,   sizeof(to_buf),   to);

    if (from_len == 0 || to_len == 0) {
        MD_LOG_ERROR("Failed to extract relative path: could not resolve '" MD_STR_FMT "' or '" MD_STR_FMT "'", MD_STR_ARG(from), MD_STR_ARG(to));
        return 0;
    }

    // 'from' anchors the result: if it identifies a file, the folder holding it is the base
    md_str_t base = {from_buf, from_len};
    if (from_buf[from_len - 1] != '/') base = md_path_folder(base);
    if (md_str_empty(base)) {
        MD_LOG_ERROR("Failed to extract folder path from '" MD_STR_FMT "'", MD_STR_ARG(from));
        return 0;
    }
    const md_str_t target = {to_buf, to_len};

    const size_t common = common_folder_len(base, target);
    if (common == 0 || common < path_root_len(base) || common < path_root_len(target)) {
        // Separate windows drives or UNC shares: no relative path between them exists
        MD_LOG_ERROR("Failed to extract relative path: '" MD_STR_FMT "' and '" MD_STR_FMT "' share no common root.", MD_STR_ARG(base), MD_STR_ARG(target));
        return 0;
    }

    const md_str_t rel_from = md_str_substr(base,   common, SIZE_MAX);
    const md_str_t rel_to   = md_str_substr(target, common, SIZE_MAX);

    // One step up for each folder left in from, or './' if it is already the common base
    const size_t up_count   = md_str_count_occur_char(rel_from, '/');
    const size_t prefix_len = up_count ? up_count * 3 : 2;
    const size_t len        = prefix_len + rel_to.len;

    if (len + 1 > out_cap) {
        MD_LOG_ERROR("Failed to extract relative path: the result does not fit within the supplied buffer.");
        return 0;
    }

    char* dst = out_buf;
    if (up_count) {
        for (size_t i = 0; i < up_count; ++i) {
            md_memcpy(dst, "../", 3);
            dst += 3;
        }
    } else {
        md_memcpy(dst, "./", 2);
        dst += 2;
    }
    if (rel_to.len) {
        md_memcpy(dst, rel_to.ptr, rel_to.len);
        dst += rel_to.len;
    }
    *dst = '\0';

    return len;
}

md_str_t md_path_make_relative(md_str_t from, md_str_t to, struct md_allocator_i* alloc) {
    MD_ASSERT(alloc);
    char  rel_buf[MD_MAX_PATH];
    const size_t len = md_path_write_relative(rel_buf, sizeof(rel_buf), from, to);
    if (len == 0) {
        return (md_str_t){0};
    }
    return md_alloc_str(alloc, md_str_from_cstrn(rel_buf, len));
}

bool md_path_is_valid(md_str_t path) {
    if (md_str_empty(path)) {
        return false;
    }
#if MD_PLATFORM_WINDOWS
    wchar_t w_path[MD_MAX_PATH];
    if (!utf8_to_utf16_path(w_path, MD_COUNTOF(w_path), path)) {
        return false;
    }
    return GetFileAttributesW(w_path) != INVALID_FILE_ATTRIBUTES;
#elif MD_PLATFORM_UNIX
    // md_str_t is not guaranteed to be zero terminated
    char buf[MD_MAX_PATH];
    if (md_str_copy_to_char_buf(buf, sizeof(buf), path) == 0) {
        return false;
    }
    return access(buf, F_OK) == 0;
#else
    MD_ASSERT(false);
    return false;
#endif
}

bool md_path_is_directory(md_str_t path) {
    if (md_str_empty(path)) {
        return false;
    }
#if MD_PLATFORM_WINDOWS
    wchar_t w_path[MD_MAX_PATH];
    if (!utf8_to_utf16_path(w_path, MD_COUNTOF(w_path), path)) {
        return false;
    }
    const DWORD attr = GetFileAttributesW(w_path);
    return attr != INVALID_FILE_ATTRIBUTES && (attr & FILE_ATTRIBUTE_DIRECTORY) != 0;
#elif MD_PLATFORM_UNIX
    // md_str_t is not guaranteed to be zero terminated
    char buf[MD_MAX_PATH];
    if (md_str_copy_to_char_buf(buf, sizeof(buf), path) == 0) {
        return false;
    }
    struct stat s;
    // S_IFDIR is a value within a bitfield, not a flag: masking against it also matches
    // sockets and block devices, so use the S_ISDIR predicate instead.
    return stat(buf, &s) == 0 && S_ISDIR(s.st_mode);
#else
    MD_ASSERT(false);
    return false;
#endif
}


// ### FORMAT ###

// The "C" locale md_vsnprintf formats in, made on first use. Each call is handed it, so neither the
// process locale (setlocale) nor the calling thread's (uselocale) has a say in what is written.
#if MD_PLATFORM_WINDOWS

#if !(defined(_UCRT) || (defined(_MSC_VER) && _MSC_VER >= 1900))
#error "md_vsnprintf takes the Universal CRT (Visual Studio 2015 or later)"
#endif

static _locale_t c_locale;
static INIT_ONCE c_locale_once = INIT_ONCE_STATIC_INIT;

static BOOL CALLBACK c_locale_init(PINIT_ONCE once, PVOID param, PVOID* ctx) {
    (void)once;
    (void)param;
    (void)ctx;
    c_locale = _create_locale(LC_ALL, "C");
    return TRUE;
}

int md_vsnprintf(char* buf, size_t cap, const char* format, va_list args) {
    InitOnceExecuteOnce(&c_locale_once, c_locale_init, NULL, NULL);
    if (c_locale) {
        // What vsnprintf is in the Universal CRT's stdio.h, with this locale in place of the thread's.
        // Not _vsnprintf_l: that one has the legacy behaviour, -1 and no terminator when it does not fit.
        const int res = __stdio_common_vsprintf(_CRT_INTERNAL_LOCAL_PRINTF_OPTIONS | _CRT_INTERNAL_PRINTF_STANDARD_SNPRINTF_BEHAVIOR,
                                                buf, cap, format, c_locale, args);
        return res < 0 ? -1 : res;
    }
    // Only if the C library could not make its own "C" locale
    return vsnprintf(buf, cap, format, args);
}

#elif MD_PLATFORM_UNIX

static locale_t c_locale;
static pthread_once_t c_locale_once = PTHREAD_ONCE_INIT;

static void c_locale_init(void) {
    c_locale = newlocale(LC_ALL_MASK, "C", (locale_t)0);
}

int md_vsnprintf(char* buf, size_t cap, const char* format, va_list args) {
    pthread_once(&c_locale_once, c_locale_init);
    if (c_locale) {
#if MD_PLATFORM_OSX
        return vsnprintf_l(buf, cap, c_locale, format, args);
#else
        // glibc has no vsnprintf_l: the thread takes the locale for the call, and gives it back
        const locale_t prev = uselocale(c_locale);
        const int res = vsnprintf(buf, cap, format, args);
        uselocale(prev);
        return res;
#endif
    }
    // Only if the C library could not make its own "C" locale
    return vsnprintf(buf, cap, format, args);
}

#endif

int md_snprintf(char* buf, size_t cap, const char* format, ...) {
    va_list args;
    va_start(args, format);
    const int res = md_vsnprintf(buf, cap, format, args);
    va_end(args);
    return res;
}

// ### FILE ###


static bool file_has_read_access(md_file_t file) {
    return (file.flags & MD_FILE_READ) != 0;
}

static bool file_has_write_access(md_file_t file) {
    return (file.flags & (MD_FILE_WRITE | MD_FILE_APPEND)) != 0;
}

static bool file_is_concurrent(md_file_t file) {
    return (file.flags & MD_FILE_CONCURRENT) != 0;
}

static bool file_is_append_only(md_file_t file) {
    return (file.flags & MD_FILE_APPEND) != 0;
}

#define MD_FILE_FLAG_VALID (1u << 31)

bool md_file_valid(md_file_t file) {
    return (file.flags & MD_FILE_FLAG_VALID) != 0;
}

#if MD_PLATFORM_WINDOWS
static md_file_time_t filetime_to_unix_ns(FILETIME ft) {
    ULARGE_INTEGER value;
    value.LowPart  = ft.dwLowDateTime;
    value.HighPart = ft.dwHighDateTime;

    // FILETIME is expressed as 100 ns intervals since 1601-01-01 UTC.
    const int64_t windows_to_unix_epoch_100ns = 116444736000000000LL;
    return ((int64_t)value.QuadPart - windows_to_unix_epoch_100ns) * 100;
}

static void fill_file_info_from_win32_data(md_file_info_t* info, DWORD attrs, uint64_t size, FILETIME access_time, FILETIME write_time) {
    MD_ASSERT(info);

    info->size = (md_file_offset_t)size;
    info->modified_time = filetime_to_unix_ns(write_time);
    info->accessed_time = filetime_to_unix_ns(access_time);

    if (attrs & FILE_ATTRIBUTE_DIRECTORY) {
        info->flags |= MD_FILE_INFO_IS_DIRECTORY;
    } else {
        info->flags |= MD_FILE_INFO_IS_REGULAR;
    }

    if (attrs & FILE_ATTRIBUTE_READONLY) {
        info->flags |= MD_FILE_INFO_IS_READONLY;
    }
}

#elif MD_PLATFORM_UNIX
static md_file_time_t timespec_to_unix_ns(time_t sec, long nsec) {
    return (md_file_time_t)sec * 1000000000LL + (md_file_time_t)nsec;
}

static void fill_file_info_from_stat(md_file_info_t* info, const struct stat* st) {
    MD_ASSERT(info);
    MD_ASSERT(st);

    info->size = (md_file_offset_t)st->st_size;

#if MD_PLATFORM_OSX
    info->modified_time = timespec_to_unix_ns(st->st_mtimespec.tv_sec, st->st_mtimespec.tv_nsec);
    info->accessed_time = timespec_to_unix_ns(st->st_atimespec.tv_sec, st->st_atimespec.tv_nsec);
#elif MD_PLATFORM_LINUX
    info->modified_time = timespec_to_unix_ns(st->st_mtim.tv_sec, st->st_mtim.tv_nsec);
    info->accessed_time = timespec_to_unix_ns(st->st_atim.tv_sec, st->st_atim.tv_nsec);
#endif

    if (S_ISDIR(st->st_mode)) {
        info->flags |= MD_FILE_INFO_IS_DIRECTORY;
    } else if (S_ISREG(st->st_mode)) {
        info->flags |= MD_FILE_INFO_IS_REGULAR;
    }

    if ((st->st_mode & S_IWUSR) == 0) {
        info->flags |= MD_FILE_INFO_IS_READONLY;
    }
}
#endif

bool md_file_info_extract(md_file_t file, md_file_info_t* out_info) {
    if (!out_info) {
        MD_LOG_ERROR("md_file_info_extract: output info was NULL");
        return false;
    }

    md_memset(out_info, 0, sizeof(md_file_info_t));

    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_info_extract: file was invalid");
        return false;
    }

#if MD_PLATFORM_WINDOWS
    BY_HANDLE_FILE_INFORMATION info = {0};
    if (!GetFileInformationByHandle((HANDLE)file.handle, &info)) {
        MD_LOG_ERROR("md_file_info_extract: failed to query file info");
        print_windows_error();
        return false;
    }

    const uint64_t size = ((uint64_t)info.nFileSizeHigh << 32) | (uint64_t)info.nFileSizeLow;
    fill_file_info_from_win32_data(out_info, info.dwFileAttributes, size, info.ftLastAccessTime, info.ftLastWriteTime);
    return true;

#elif MD_PLATFORM_UNIX
    struct stat st = {0};
    if (fstat(file.fd, &st) != 0) {
        MD_LOG_ERROR("md_file_info_extract: failed to query file info");
        return false;
    }

    fill_file_info_from_stat(out_info, &st);
    return true;

#else
    return false;
#endif
}

bool md_file_info_extract_from_path(md_str_t filename, md_file_info_t* out_info) {
    if (!out_info) {
        MD_LOG_ERROR("md_file_info_extract_from_path: output info was NULL");
        return false;
    }

    md_memset(out_info, 0, sizeof(md_file_info_t));

    if (!filename.ptr || filename.len == 0) {
        MD_LOG_ERROR("md_file_info_extract_from_path: filename was empty");
        return false;
    }

#if MD_PLATFORM_WINDOWS
    wchar_t w_file[MD_MAX_PATH] = {0};
    if (!utf8_to_utf16_path(w_file, MD_COUNTOF(w_file), filename)) {
        MD_LOG_ERROR("md_file_info_extract_from_path: failed to convert path to UTF-16");
        return false;
    }

    WIN32_FILE_ATTRIBUTE_DATA data = {0};
    if (!GetFileAttributesExW(w_file, GetFileExInfoStandard, &data)) {
        MD_LOG_ERROR("md_file_info_extract_from_path: failed to query file info");
        print_windows_error();
        return false;
    }

    const uint64_t size = ((uint64_t)data.nFileSizeHigh << 32) | (uint64_t)data.nFileSizeLow;
    fill_file_info_from_win32_data(out_info, data.dwFileAttributes, size, data.ftLastAccessTime, data.ftLastWriteTime);
    return true;

#elif MD_PLATFORM_UNIX
    md_temp_scope_t temp_scope = md_temp_begin();
    md_str_t path = md_alloc_str(md_temp_allocator(temp_scope), filename);
    struct stat st = {0};
    if (stat(path.ptr, &st) != 0) {
        MD_LOG_ERROR("md_file_info_extract_from_path: failed to query file info");
        md_temp_end(temp_scope);
        return false;
    }

    fill_file_info_from_stat(out_info, &st);
    md_temp_end(temp_scope);
    return true;

#else
    return false;
#endif
}

bool md_file_open(md_file_t* out_file, md_str_t filename, md_file_flags_t flags) {
    if (!out_file) {
        MD_LOG_ERROR("md_file_open: output file was NULL");
        return false;
    }

    if (!filename.ptr || filename.len == 0) {
        MD_LOG_ERROR("md_file_open: filename was empty");
        return false;
    }

    const bool want_read = (flags & MD_FILE_READ) != 0;
    const bool want_write = (flags & (MD_FILE_WRITE | MD_FILE_APPEND)) != 0;
    const bool want_append = (flags & MD_FILE_APPEND) != 0;
    const bool want_create = (flags & MD_FILE_CREATE) != 0 || want_append;
    const bool want_truncate = (flags & MD_FILE_TRUNCATE) != 0;

    if (!want_read && !want_write) {
        MD_LOG_ERROR("md_file_open: no access mode specified");
        return false;
    }

    if ((flags & MD_FILE_CREATE) && !want_write) {
        MD_LOG_ERROR("md_file_open: MD_FILE_CREATE requires write access");
        return false;
    }

    if (want_truncate && !want_write) {
        MD_LOG_ERROR("md_file_open: MD_FILE_TRUNCATE requires write access");
        return false;
    }

    if (want_append && want_truncate) {
        MD_LOG_ERROR("md_file_open: MD_FILE_APPEND and MD_FILE_TRUNCATE are mutually exclusive");
        return false;
    }

    const bool want_concurrent = (flags & MD_FILE_CONCURRENT) != 0;
    if (want_concurrent && want_append) {
        MD_LOG_ERROR("md_file_open: MD_FILE_CONCURRENT and MD_FILE_APPEND are mutually exclusive");
        return false;
    }
    if ((flags & MD_FILE_SEQUENTIAL) && (flags & MD_FILE_RANDOM)) {
        MD_LOG_ERROR("md_file_open: MD_FILE_SEQUENTIAL and MD_FILE_RANDOM are mutually exclusive");
        return false;
    }

#if MD_PLATFORM_WINDOWS
    wchar_t w_file[MD_MAX_PATH] = {0};
    const int w_file_len = MultiByteToWideChar(CP_UTF8, 0, filename.ptr, (int)filename.len, w_file, MD_COUNTOF(w_file));
    if (w_file_len <= 0 || w_file_len >= (int)MD_COUNTOF(w_file)) {
        MD_LOG_ERROR("md_file_open: failed to convert path to UTF-16");
        return false;
    }
    w_file[w_file_len] = L'\0';

    DWORD desired_access = 0;
    if (want_read) {
        desired_access |= GENERIC_READ;
    }
    if (flags & MD_FILE_WRITE) {
        desired_access |= GENERIC_WRITE;
    }
    if (want_append) {
        desired_access |= FILE_APPEND_DATA;
    }

    DWORD creation_disposition = OPEN_EXISTING;
    if (want_truncate && want_create) {
        creation_disposition = CREATE_ALWAYS;
    } else if (want_truncate) {
        creation_disposition = TRUNCATE_EXISTING;
    } else if (want_create) {
        creation_disposition = OPEN_ALWAYS;
    }

    // A concurrent handle is overlapped: the I/O manager serializes every request on a synchronous handle, and an
    // overlapped one has no file pointer for them to share
    DWORD attributes = FILE_ATTRIBUTE_NORMAL;
    if (want_concurrent)           attributes |= FILE_FLAG_OVERLAPPED;
    if (flags & MD_FILE_SEQUENTIAL) attributes |= FILE_FLAG_SEQUENTIAL_SCAN;
    if (flags & MD_FILE_RANDOM)     attributes |= FILE_FLAG_RANDOM_ACCESS;

    HANDLE handle = CreateFileW(
        w_file,
        desired_access,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        creation_disposition,
        attributes,
        NULL);

    if (handle == INVALID_HANDLE_VALUE) {
        //MD_LOG_ERROR("md_file_open: failed to open file");
        //print_windows_error();
        return false;
    }

    *out_file = (md_file_t){.handle = handle, .flags = (uint32_t)flags | MD_FILE_FLAG_VALID};
    return true;

#elif MD_PLATFORM_UNIX
    md_temp_scope_t temp_scope = md_temp_begin();
    int open_flags = 0;
    if (want_read && want_write) {
        open_flags |= O_RDWR;
    } else if (want_read) {
        open_flags |= O_RDONLY;
    } else {
        open_flags |= O_WRONLY;
    }

    if (want_create) {
        open_flags |= O_CREAT;
    }
    if (want_truncate) {
        open_flags |= O_TRUNC;
    }
    if (want_append) {
        open_flags |= O_APPEND;
    }

#ifdef O_CLOEXEC
    open_flags |= O_CLOEXEC;
#endif

    md_str_t path = md_alloc_str(md_temp_allocator(temp_scope), filename);
    const mode_t create_mode = S_IRUSR | S_IWUSR | S_IRGRP | S_IROTH;

    int fd = -1;
    do {
        fd = open(path.ptr, open_flags, create_mode);
    } while (fd == -1 && errno == EINTR);

    if (fd == -1) {
        md_temp_end(temp_scope);
        return false;
    }

    // The hints. MD_FILE_CONCURRENT needs nothing here: pread and pwrite take no position and run concurrently.
    if (flags & (MD_FILE_SEQUENTIAL | MD_FILE_RANDOM)) {
#if defined(__APPLE__)
        fcntl(fd, F_RDAHEAD, (flags & MD_FILE_SEQUENTIAL) ? 1 : 0);
#elif defined(POSIX_FADV_SEQUENTIAL)
        posix_fadvise(fd, 0, 0, (flags & MD_FILE_SEQUENTIAL) ? POSIX_FADV_SEQUENTIAL : POSIX_FADV_RANDOM);
#endif
    }

    *out_file = (md_file_t){.fd = fd, .flags = (uint32_t)flags | MD_FILE_FLAG_VALID};
    md_temp_end(temp_scope);
    return true;

#else
    return false;
#endif
}

bool md_file_close(md_file_t* file) {
    if (!file || !md_file_valid(*file)) {
        MD_LOG_ERROR("md_file_close: file was invalid");
        return false;
    }

    md_file_t tmp = *file;

#if MD_PLATFORM_WINDOWS
    if (!CloseHandle((HANDLE)tmp.handle)) {
        MD_LOG_ERROR("md_file_close: failed to close file");
        print_windows_error();
        return false;
    }
#elif MD_PLATFORM_UNIX
    for (;;) {
        if (close(tmp.fd) == 0) {
            break;
        }
        if (errno == EINTR) {
            continue;
        }
        MD_LOG_ERROR("md_file_close: failed to close file");
        return false;
    }
#endif
	md_memset(file, 0, sizeof(md_file_t));
    return true;
}

md_file_offset_t md_file_tell(md_file_t file) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_tell: file was invalid");
        return -1;
    }
    if (file_is_concurrent(file)) {
        MD_LOG_ERROR("md_file_tell: a handle opened with MD_FILE_CONCURRENT has no position");
        return -1;
    }

#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER zero = {0};
    LARGE_INTEGER pos = {0};
    if (!SetFilePointerEx((HANDLE)file.handle, zero, &pos, FILE_CURRENT)) {
        MD_LOG_ERROR("md_file_tell: failed to query file position");
        print_windows_error();
        return -1;
    }
    return (md_file_offset_t)pos.QuadPart;

#elif MD_PLATFORM_UNIX
    off_t pos = lseek(file.fd, 0, SEEK_CUR);
    if (pos == (off_t)-1) {
        MD_LOG_ERROR("md_file_tell: failed to query file position");
        return -1;
    }
    return (md_file_offset_t)pos;

#else
    return -1;
#endif
}

md_file_offset_t md_file_size(md_file_t file) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_size: file was invalid");
        return -1;
    }

#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER size = {0};
    if (!GetFileSizeEx((HANDLE)file.handle, &size)) {
        MD_LOG_ERROR("md_file_size: failed to query file size");
        print_windows_error();
        return -1;
    }
    return (md_file_offset_t)size.QuadPart;

#elif MD_PLATFORM_UNIX
    struct stat st = {0};
    if (fstat(file.fd, &st) != 0) {
        MD_LOG_ERROR("md_file_size: failed to query file size");
        return -1;
    }
    return (md_file_offset_t)st.st_size;

#else
    return -1;
#endif
}

bool md_file_seek(md_file_t file, md_file_offset_t offset, md_file_seek_origin_t origin) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_seek: file was invalid");
        return false;
    }
    if (file_is_concurrent(file)) {
        MD_LOG_ERROR("md_file_seek: a handle opened with MD_FILE_CONCURRENT has no position");
        return false;
    }

#if MD_PLATFORM_WINDOWS
    DWORD move_method = 0;
    switch (origin) {
    case MD_FILE_BEG: move_method = FILE_BEGIN; break;
    case MD_FILE_CUR: move_method = FILE_CURRENT; break;
    case MD_FILE_END: move_method = FILE_END; break;
    default:
        MD_LOG_ERROR("md_file_seek: invalid seek origin");
        return false;
    }

    LARGE_INTEGER distance;
    distance.QuadPart = offset;
    if (!SetFilePointerEx((HANDLE)file.handle, distance, NULL, move_method)) {
        MD_LOG_ERROR("md_file_seek: failed to seek file");
        print_windows_error();
        return false;
    }
    return true;

#elif MD_PLATFORM_UNIX
    int whence = 0;
    switch (origin) {
    case MD_FILE_BEG: whence = SEEK_SET; break;
    case MD_FILE_CUR: whence = SEEK_CUR; break;
    case MD_FILE_END: whence = SEEK_END; break;
    default:
        MD_LOG_ERROR("md_file_seek: invalid seek origin");
        return false;
    }

    if (lseek(file.fd, (off_t)offset, whence) == (off_t)-1) {
        MD_LOG_ERROR("md_file_seek: failed to seek file");
        return false;
    }
    return true;

#else
    return false;
#endif
}

size_t md_file_read(md_file_t file, void* ptr, size_t num_bytes) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_read: file was invalid");
        return 0;
    }
    if (!file_has_read_access(file)) {
        MD_LOG_ERROR("md_file_read: file was not opened for reading");
        return 0;
    }
    if (file_is_concurrent(file)) {
        MD_LOG_ERROR("md_file_read: a handle opened with MD_FILE_CONCURRENT is read at offsets only (md_file_read_at)");
        return 0;
    }
    if (!ptr && num_bytes > 0) {
        MD_LOG_ERROR("md_file_read: buffer was NULL");
        return 0;
    }

#if MD_PLATFORM_WINDOWS
    char* out = (char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const DWORD chunk = (DWORD)MD_MIN(remaining, (size_t)UINT32_MAX);
        DWORD transferred = 0;

        if (!ReadFile((HANDLE)file.handle, out + total, chunk, &transferred, NULL)) {
            MD_LOG_ERROR("md_file_read: failed to read file");
            print_windows_error();
            break;
        }
        if (transferred == 0) {
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#elif MD_PLATFORM_UNIX
    char* out = (char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const size_t chunk = MD_MIN(remaining, (size_t)0x7ffff000);
        ssize_t transferred = read(file.fd, out + total, chunk);

        if (transferred < 0) {
            if (errno == EINTR) {
                continue;
            }
            MD_LOG_ERROR("md_file_read: failed to read file");
            break;
        }
        if (transferred == 0) {
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#else
    return 0;
#endif
}

size_t md_file_write(md_file_t file, const void* ptr, size_t num_bytes) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_write: file was invalid");
        return 0;
    }
    if (!file_has_write_access(file)) {
        MD_LOG_ERROR("md_file_write: file was not opened for writing");
        return 0;
    }
    if (file_is_concurrent(file)) {
        MD_LOG_ERROR("md_file_write: a handle opened with MD_FILE_CONCURRENT is written at offsets only (md_file_write_at)");
        return 0;
    }
    if (!ptr && num_bytes > 0) {
        MD_LOG_ERROR("md_file_write: buffer was NULL");
        return 0;
    }

#if MD_PLATFORM_WINDOWS
    const char* in = (const char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const DWORD chunk = (DWORD)MD_MIN(remaining, (size_t)UINT32_MAX);
        DWORD transferred = 0;

        if (!WriteFile((HANDLE)file.handle, in + total, chunk, &transferred, NULL)) {
            MD_LOG_ERROR("md_file_write: failed to write file");
            print_windows_error();
            break;
        }
        if (transferred == 0) {
            MD_LOG_ERROR("md_file_write: zero-byte write");
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#elif MD_PLATFORM_UNIX
    const char* in = (const char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const size_t chunk = MD_MIN(remaining, (size_t)0x7ffff000);
        ssize_t transferred = write(file.fd, in + total, chunk);

        if (transferred < 0) {
            if (errno == EINTR) {
                continue;
            }
            MD_LOG_ERROR("md_file_write: failed to write file");
            break;
        }
        if (transferred == 0) {
            MD_LOG_ERROR("md_file_write: zero-byte write");
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#else
    return 0;
#endif
}

#if MD_PLATFORM_WINDOWS
// One read or write of up to 4 GB at pos. On an overlapped (concurrent) handle with an event of its own, so that calls
// from several threads each wait for theirs. On a synchronous handle the OVERLAPPED gives the offset, and the call moves
// the file pointer, which the caller puts back. False on failure, with the error in *err (ERROR_HANDLE_EOF at the end).
static bool win_positional_io(HANDLE h, bool concurrent, bool write, uint64_t pos, void* buf, DWORD bytes, DWORD* transferred, DWORD* err) {
    OVERLAPPED ov = {0};
    ov.Offset     = (DWORD)(pos & 0xffffffffu);
    ov.OffsetHigh = (DWORD)(pos >> 32);
    *transferred = 0;
    *err = 0;
    if (concurrent) {
        ov.hEvent = CreateEventW(NULL, TRUE, FALSE, NULL);
        if (!ov.hEvent) {
            *err = GetLastError();
            return false;
        }
    }
    BOOL ok = write ? WriteFile(h, buf, bytes, transferred, &ov) : ReadFile(h, buf, bytes, transferred, &ov);
    if (!ok) {
        *err = GetLastError();
        if (concurrent && *err == ERROR_IO_PENDING) {
            ok = GetOverlappedResult(h, &ov, transferred, TRUE);
            *err = ok ? 0 : GetLastError();
        }
    }
    if (concurrent) CloseHandle(ov.hEvent);
    return ok != 0;
}

// The file pointer of a synchronous handle, which a positional call moves: kept and put back, so that positional calls
// leave it where it was, as pread and pwrite do
static bool win_get_pointer(HANDLE h, LARGE_INTEGER* pos) {
    LARGE_INTEGER zero = {0};
    return SetFilePointerEx(h, zero, pos, FILE_CURRENT) != 0;
}
#endif

size_t md_file_read_at(md_file_t file, md_file_offset_t offset, void* ptr, size_t num_bytes) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_read_at: file was invalid");
        return 0;
    }
    if (!file_has_read_access(file)) {
        MD_LOG_ERROR("md_file_read_at: file was not opened for reading");
        return 0;
    }
    if (offset < 0) {
        MD_LOG_ERROR("md_file_read_at: offset was negative");
        return 0;
    }
    if (!ptr && num_bytes > 0) {
        MD_LOG_ERROR("md_file_read_at: buffer was NULL");
        return 0;
    }

#if MD_PLATFORM_WINDOWS
    HANDLE h = (HANDLE)file.handle;
    const bool concurrent = file_is_concurrent(file);
    LARGE_INTEGER kept = {0};
    const bool restore = !concurrent && win_get_pointer(h, &kept);
    char* out = (char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const DWORD chunk = (DWORD)MD_MIN(remaining, (size_t)UINT32_MAX);
        const uint64_t pos = (uint64_t)(offset + (md_file_offset_t)total);

        DWORD transferred = 0, err = 0;
        if (!win_positional_io(h, concurrent, false, pos, out + total, chunk, &transferred, &err)) {
            if (err == ERROR_HANDLE_EOF) {
                break;
            }
            MD_LOG_ERROR("md_file_read_at: failed to read file");
            SetLastError(err);
            print_windows_error();
            break;
        }
        if (transferred == 0) {
            break;
        }

        total += (size_t)transferred;
    }

    if (restore) SetFilePointerEx(h, kept, NULL, FILE_BEGIN);
    return total;

#elif MD_PLATFORM_UNIX
    char* out = (char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const size_t chunk = MD_MIN(remaining, (size_t)0x7ffff000);
        ssize_t transferred = pread(file.fd, out + total, chunk, (off_t)(offset + (md_file_offset_t)total));

        if (transferred < 0) {
            if (errno == EINTR) {
                continue;
            }
            MD_LOG_ERROR("md_file_read_at: failed to read file");
            break;
        }
        if (transferred == 0) {
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#else
    return 0;
#endif
}

size_t md_file_write_at(md_file_t file, md_file_offset_t offset, const void* ptr, size_t num_bytes) {
    if (!md_file_valid(file)) {
        MD_LOG_ERROR("md_file_write_at: file was invalid");
        return 0;
    }
    if (!file_has_write_access(file)) {
        MD_LOG_ERROR("md_file_write_at: file was not opened for writing");
        return 0;
    }
    if (file_is_append_only(file)) {
        MD_LOG_ERROR("md_file_write_at: append-only handles do not support positional writes");
        return 0;
    }
    if (offset < 0) {
        MD_LOG_ERROR("md_file_write_at: offset was negative");
        return 0;
    }
    if (!ptr && num_bytes > 0) {
        MD_LOG_ERROR("md_file_write_at: buffer was NULL");
        return 0;
    }

#if MD_PLATFORM_WINDOWS
    HANDLE h = (HANDLE)file.handle;
    const bool concurrent = file_is_concurrent(file);
    LARGE_INTEGER kept = {0};
    const bool restore = !concurrent && win_get_pointer(h, &kept);
    const char* in = (const char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const DWORD chunk = (DWORD)MD_MIN(remaining, (size_t)UINT32_MAX);
        const uint64_t pos = (uint64_t)(offset + (md_file_offset_t)total);

        DWORD transferred = 0, err = 0;
        if (!win_positional_io(h, concurrent, true, pos, (void*)(in + total), chunk, &transferred, &err)) {
            MD_LOG_ERROR("md_file_write_at: failed to write file");
            SetLastError(err);
            print_windows_error();
            break;
        }
        if (transferred == 0) {
            MD_LOG_ERROR("md_file_write_at: zero-byte write");
            break;
        }

        total += (size_t)transferred;
    }

    if (restore) SetFilePointerEx(h, kept, NULL, FILE_BEGIN);
    return total;

#elif MD_PLATFORM_UNIX
    const char* in = (const char*)ptr;
    size_t total = 0;

    while (total < num_bytes) {
        const size_t remaining = num_bytes - total;
        const size_t chunk = MD_MIN(remaining, (size_t)0x7ffff000);
        ssize_t transferred = pwrite(file.fd, in + total, chunk, (off_t)(offset + (md_file_offset_t)total));

        if (transferred < 0) {
            if (errno == EINTR) {
                continue;
            }
            MD_LOG_ERROR("md_file_write_at: failed to write file");
            break;
        }
        if (transferred == 0) {
            MD_LOG_ERROR("md_file_write_at: zero-byte write");
            break;
        }

        total += (size_t)transferred;
    }

    return total;

#else
    return 0;
#endif
}

size_t md_file_printf(md_file_t file, const char* format, ...) {
    if (!format) {
        MD_LOG_ERROR("md_file_printf: format was NULL");
        return 0;
    }

    char stack_buf[1024];

    va_list args;
    va_start(args, format);

    va_list probe_args;
    va_copy(probe_args, args);
    const int count = md_vsnprintf(stack_buf, sizeof(stack_buf), format, probe_args);
    va_end(probe_args);

    if (count < 0) {
        va_end(args);
        MD_LOG_ERROR("md_file_printf: formatting failed");
        return 0;
    }

    if ((size_t)count < sizeof(stack_buf)) {
        va_end(args);
        return md_file_write(file, stack_buf, (size_t)count);
    }

    const size_t buf_size = (size_t)count + 1;
    md_temp_scope_t temp = md_temp_begin();
    bool args_active = true;
    size_t result = 0;
    char* heap_buf = (char*)md_temp_alloc(temp, buf_size);
    if (!heap_buf) {
        MD_LOG_ERROR("md_file_printf: failed to allocate formatting buffer");
        goto done;
    }

    const int written = md_vsnprintf(heap_buf, buf_size, format, args);
    va_end(args);
    args_active = false;

    if (written < 0) {
        MD_LOG_ERROR("md_file_printf: formatting failed");
        goto done;
    }

    result = md_file_write(file, heap_buf, (size_t)written);

done:
    if (args_active) va_end(args);
    md_temp_end(temp);
    return result;
}

md_str_t md_load_textfile(md_str_t filename, struct md_allocator_i* alloc) {
    MD_ASSERT(alloc);
    md_file_t file = {0};
    md_str_t result = {0};
    if (md_file_open(&file, filename, MD_FILE_READ)) {
        size_t file_size = md_file_size(file);
        char* mem = md_alloc(alloc, file_size + 1);
        if (mem) {
            size_t read_size = md_file_read(file, mem, file_size);
            if (read_size == file_size) {
                mem[file_size] = '\0'; // Zero terminate as a nice guy
                result.ptr = mem;
                result.len = file_size;
            }
            else {
                MD_LOG_ERROR("Failed to read full textfile '" MD_STR_FMT "'", MD_STR_ARG(filename));
                md_free(alloc, mem, file_size + 1);
            }
        } else {
            MD_LOG_ERROR("Could not allocate %zu bytes for file '" MD_STR_FMT "'", file_size + 1, MD_STR_ARG(filename));
        }
        md_file_close(&file);
    }
    return result;
}

// ### TICKS ###

md_tick_t md_tick_now(void) {
#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER t;
    QueryPerformanceCounter(&t);
    return t.QuadPart;
#elif MD_PLATFORM_UNIX
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec * 1000000000 + t.tv_nsec;
#else
    MD_ASSERT(false);
#endif
}

double md_tick_to_nanoseconds(md_tick_t ticks) {
#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER frequency;
    QueryPerformanceFrequency(&frequency);
    // 1E9, not 1E6: ticks/frequency is a count of seconds, and this returns nanoseconds. With
    // 1E6 it returned microseconds - a thousandfold error that went unnoticed because the
    // function had no callers and nothing compared it against its two siblings.
    return (ticks * 1E9) / (double)frequency.QuadPart;
#elif MD_PLATFORM_UNIX
    return (double)ticks;
#else
    MD_ASSERT(false);
#endif
}

double md_tick_to_milliseconds(md_tick_t ticks) {
#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER frequency;
    QueryPerformanceFrequency(&frequency);
    return (ticks * 1E3) / (double)frequency.QuadPart;
#elif MD_PLATFORM_UNIX
    return ticks * 1.0e-6;
#else
    MD_ASSERT(false);
#endif
}

double md_tick_to_seconds(md_tick_t ticks) {
#if MD_PLATFORM_WINDOWS
    LARGE_INTEGER frequency;
    QueryPerformanceFrequency(&frequency);
    return (double)(ticks) / (double)frequency.QuadPart;
#elif MD_PLATFORM_UNIX
    return ticks * 1.0e-9;
#else
    MD_ASSERT(false);
#endif
}

// MEM
// Linux equivalent of virtual memory allocation is partly taken from here
// https://forums.pcsx2.net/Thread-blog-VirtualAlloc-on-Linux

size_t md_os_physical_ram(void) {
#if MD_PLATFORM_WINDOWS
    MEMORYSTATUSEX status = {
        .dwLength = sizeof(MEMORYSTATUSEX),
    };
    GlobalMemoryStatusEx(&status);
    return (size_t)status.ullTotalPhys;
#elif MD_PLATFORM_UNIX
    long pages = sysconf(_SC_PHYS_PAGES);
    long page_size = sysconf(_SC_PAGE_SIZE);
    return (size_t)(pages * page_size);
#else
    MD_ASSERT(false);
    return 0;
#endif
}

size_t md_os_num_processors(void) {
#if MD_PLATFORM_WINDOWS
    SYSTEM_INFO sysinfo;
    GetSystemInfo(&sysinfo);
    int num_cpu = sysinfo.dwNumberOfProcessors;
    return (size_t)num_cpu;
#elif MD_PLATFORM_UNIX
    int num_cpu = sysconf(_SC_NPROCESSORS_ONLN);
    return (size_t)num_cpu;
#else
    MD_ASSERT(false);
    return 0;
#endif
}

static size_t page_size = 0;

size_t md_vm_page_size(void) {
    if (!page_size) {
#if MD_PLATFORM_WINDOWS
        SYSTEM_INFO info;
        GetSystemInfo(&info);
        page_size = info.dwPageSize;
#elif MD_PLATFORM_UNIX
        page_size = sysconf(_SC_PAGE_SIZE);
#else
        MD_ASSERT(false);
#endif
    }
    return page_size;
}

void* md_vm_reserve(size_t size) {
    const size_t gb_snapped_size = MD_ALIGN_TO(size, MD_GIGABYTES(1));
#if MD_PLATFORM_WINDOWS
    return VirtualAlloc(0, gb_snapped_size, MEM_RESERVE, PAGE_NOACCESS);
#elif MD_PLATFORM_UNIX
    void* result = mmap(0, gb_snapped_size, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    MD_ASSERT(result != MAP_FAILED);
    return result;
#else
    MD_ASSERT(false);
#endif
}

void md_vm_release(void* ptr, size_t size) {
#if MD_PLATFORM_WINDOWS
    (void)size;
    VirtualFree(ptr, 0, MEM_RELEASE);
#elif MD_PLATFORM_UNIX
    size_t gb_snapped_size = MD_ALIGN_TO(size, MD_GIGABYTES(1));
    int result;
    //result = madvise(ptr, -1, MADV_DONTNEED);
    //MD_ASSERT(result == 0);
    result = munmap(ptr, gb_snapped_size);
    MD_ASSERT(result == 0);
    (void)result;
#else
    MD_ASSERT(false);
#endif
}

void* md_vm_map(size_t size) {
    if (!size) return NULL;
    const size_t page_snapped_size = MD_ALIGN_TO(size, md_vm_page_size());
#if MD_PLATFORM_WINDOWS
    return VirtualAlloc(NULL, page_snapped_size, MEM_RESERVE | MEM_COMMIT, PAGE_READWRITE);
#elif MD_PLATFORM_UNIX
    void* result = mmap(0, page_snapped_size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    return result == MAP_FAILED ? NULL : result;
#else
    MD_ASSERT(false);
    return NULL;
#endif
}

void md_vm_unmap(void* ptr, size_t size) {
    if (!ptr) return;
#if MD_PLATFORM_WINDOWS
    (void)size;
    BOOL result = VirtualFree(ptr, 0, MEM_RELEASE);
    MD_ASSERT(result);
    (void)result;
#elif MD_PLATFORM_UNIX
    int result = munmap(ptr, MD_ALIGN_TO(size, md_vm_page_size()));
    MD_ASSERT(result == 0);
    (void)result;
#else
    MD_ASSERT(false);
#endif
}

void md_vm_commit(void* ptr, size_t size) {
    const size_t page_snapped_size = MD_ALIGN_TO(size, md_vm_page_size());
#if MD_PLATFORM_WINDOWS
    void* result = VirtualAlloc(ptr, page_snapped_size, MEM_COMMIT, PAGE_READWRITE);
    (void)result;
    MD_ASSERT(result != NULL);
#elif MD_PLATFORM_UNIX
    int result = mprotect(ptr, page_snapped_size, PROT_READ | PROT_WRITE);
    MD_ASSERT(result == 0);
    (void)result;
#else
    MD_ASSERT(false);
#endif
}

void md_vm_decommit(void* ptr, size_t size) {
#if MD_PLATFORM_WINDOWS
#if MD_COMPILER_MSVC
#   pragma warning(suppress : 6250)
#endif
    VirtualFree(ptr, size, MEM_DECOMMIT);
#elif MD_PLATFORM_UNIX
    int result;
    size_t page_snapped_size = MD_ALIGN_TO(size, md_vm_page_size());
#if defined(__APPLE__)
    // MADV_DONTNEED does not free the pages on macOS (they stay resident with their contents).
    // Remapping the range as fresh anonymous memory is what actually returns them to the system.
    void* mapped = mmap(ptr, page_snapped_size, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE | MAP_FIXED, -1, 0);
    result = (mapped == MAP_FAILED) ? -1 : 0;
    MD_ASSERT(result == 0);
#else
    result = mprotect(ptr, page_snapped_size, PROT_NONE);
    MD_ASSERT(result == 0);
    result = madvise(ptr, page_snapped_size, MADV_DONTNEED);
    MD_ASSERT(result == 0);
#endif
    (void)result;
#else
    MD_ASSERT(false);
#endif
}



// ### THREAD ###

// Thread
md_thread_t* md_thread_create(md_thread_entry func, void* user_data) {
#if MD_PLATFORM_WINDOWS
    DWORD unused;
    HANDLE id = CreateThread(NULL, 0, (LPTHREAD_START_ROUTINE)func, user_data, 0, &unused);
    return (md_thread_t*)id;
#elif MD_PLATFORM_UNIX
#if MD_COMPILER_GCC
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wcast-function-type"
#elif MD_COMPILER_CLANG
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wcast-function-type"
#endif
    pthread_t thread;
    pthread_create(&thread, NULL, (void* (*)(void*))func, user_data);
    return (md_thread_t*)thread;
#if MD_COMPILER_GCC
#pragma GCC diagnostic pop
#elif MD_COMPILER_CLANG
#pragma clang diagnostic pop
#endif
#else
    MD_ASSERT(false);
#endif
}

void md_thread_detach(md_thread_t* thread) {
#if MD_PLATFORM_WINDOWS
    CloseHandle((HANDLE)thread);
#elif MD_PLATFORM_UNIX
    pthread_detach((pthread_t)thread);
#else
    MD_ASSERT(false);
#endif
}

bool md_thread_join(md_thread_t* thread) {
#if MD_PLATFORM_WINDOWS
    WaitForSingleObject((HANDLE)thread, INFINITE);
    return CloseHandle((HANDLE)thread);
#elif MD_PLATFORM_UNIX
    return pthread_join((pthread_t)thread, NULL) == 0;
#else
    MD_ASSERT(false);
#endif
}

md_thread_id_t md_thread_get_id(md_thread_t* thread) {
#if MD_PLATFORM_WINDOWS
    return GetThreadId((HANDLE)thread);
#elif MD_PLATFORM_UNIX
    return (md_thread_id_t)thread;
#else
    MD_ASSERT(false);
#endif
}

md_thread_id_t md_thread_id(void) {
#if MD_PLATFORM_WINDOWS
    return GetCurrentThreadId();
#elif MD_PLATFORM_UNIX
    return (md_thread_id_t)pthread_self();
#else
    MD_ASSERT(false);
#endif
}

bool md_thread_key_create(md_thread_key_t* key, md_thread_exit callback) {
    MD_ASSERT(key);
    if (!callback) {
        MD_LOG_ERROR("OS: callback was NULL");
        return false;
    }

#if MD_PLATFORM_WINDOWS
    DWORD idx = FlsAlloc(callback);
	if (idx == FLS_OUT_OF_INDEXES) {
		MD_LOG_ERROR("OS: failed to create thread local storage key");
		return false;
	}
	*key = (md_thread_key_t)(uintptr_t)idx;
	return true;
#elif MD_PLATFORM_UNIX
    int ret = pthread_key_create(key, callback);
    return ret == 0;
#else
    MD_ASSERT(false);
    return false;
#endif
}

void md_thread_key_delete(md_thread_key_t key) {
#if MD_PLATFORM_WINDOWS
	FlsFree((DWORD)(uintptr_t)key);
#elif MD_PLATFORM_UNIX
	pthread_key_delete(key);
#else
	MD_ASSERT(false);
#endif
}

void md_thread_key_set_value(md_thread_key_t key, void* value) {
#if MD_PLATFORM_WINDOWS
	FlsSetValue((DWORD)(uintptr_t)key, value);
    #elif MD_PLATFORM_UNIX
    pthread_setspecific(key, value);
#else
    MD_ASSERT(false);
#endif
}

void md_thread_sleep(size_t milliseconds) {
#if MD_PLATFORM_WINDOWS
    Sleep((DWORD)milliseconds);
#elif MD_PLATFORM_UNIX
    usleep(milliseconds * 1000);
#else
    MD_ASSERT(false);
#endif
}

// ### MUTEX ###

bool md_mutex_init(md_mutex_t* mutex) {
#if MD_PLATFORM_WINDOWS
    return InitializeCriticalSectionAndSpinCount((CRITICAL_SECTION*)mutex, 2000);
#elif MD_PLATFORM_UNIX
    return pthread_mutex_init((pthread_mutex_t*)mutex, NULL) == 0;
#else
    MD_ASSERT(false);
#endif
}

md_mutex_t md_mutex_create(void) {
#if MD_PLATFORM_WINDOWS
    md_mutex_t mutex;
    md_mutex_init(&mutex);
    return mutex;
#elif MD_PLATFORM_UNIX
    md_mutex_t mutex;
    md_mutex_init(&mutex);
    return mutex;
#else
    MD_ASSERT(false);
#endif
}

void md_mutex_destroy(md_mutex_t* mutex) {
#if MD_PLATFORM_WINDOWS
    DeleteCriticalSection((CRITICAL_SECTION*)mutex);
#elif MD_PLATFORM_UNIX
    const int res = pthread_mutex_destroy((pthread_mutex_t*)mutex);
    MD_ASSERT(res == 0);
    (void)res;
#else
    MD_ASSERT(false);
#endif
}

void md_mutex_lock(md_mutex_t* mutex) {
#if MD_PLATFORM_WINDOWS
    EnterCriticalSection((CRITICAL_SECTION*)mutex);
#elif MD_PLATFORM_UNIX
    const int res = pthread_mutex_lock((pthread_mutex_t*)mutex);
    MD_ASSERT(res == 0);
    (void)res;
#else
    MD_ASSERT(false);
#endif
}

bool md_mutex_try_lock(md_mutex_t* mutex) {
#if MD_PLATFORM_WINDOWS
    return TryEnterCriticalSection((CRITICAL_SECTION*)mutex);
#elif MD_PLATFORM_UNIX
    return pthread_mutex_trylock((pthread_mutex_t*)mutex) == 0;
#else
    MD_ASSERT(false);
#endif
}

void md_mutex_unlock(md_mutex_t* mutex) {
#if MD_PLATFORM_WINDOWS
    LeaveCriticalSection((CRITICAL_SECTION*)mutex);
#elif MD_PLATFORM_UNIX
    const int res = pthread_mutex_unlock((pthread_mutex_t*)mutex);
    MD_ASSERT(res == 0);
    (void)res;
#else
    MD_ASSERT(false);
#endif
}



// ### SEMAPHORE ###

bool md_semaphore_init(md_semaphore_t* semaphore, size_t initial_count) {
    MD_ASSERT(initial_count < INT32_MAX);
#if MD_PLATFORM_WINDOWS
    semaphore->_data[0] = CreateSemaphoreA(NULL, (LONG)initial_count, MAXLONG, NULL);
    return semaphore->_data[0] != NULL;
#elif MD_PLATFORM_LINUX
    return sem_init((sem_t*)semaphore, 0, (uint32_t)initial_count) == 0;
#elif MD_PLATFORM_OSX
    semaphore_t sema;
    mach_port_t self = mach_task_self();
    kern_return_t ret = semaphore_create(self, &sema, SYNC_POLICY_FIFO, (int)initial_count);
    if (ret != KERN_SUCCESS) {
        MD_LOG_ERROR("Failed to initialize semaphore");
    }
    md_memcpy(semaphore, &sema, sizeof(semaphore_t));
    return ret == KERN_SUCCESS;
#endif
}

void md_semaphore_destroy(md_semaphore_t* semaphore) {
#if MD_PLATFORM_WINDOWS
    const bool ok = CloseHandle((HANDLE)semaphore->_data[0]);
#elif MD_PLATFORM_LINUX
    const bool ok = sem_destroy((sem_t*)semaphore) == 0;
#elif MD_PLATFORM_OSX
    semaphore_t sema;
    md_memcpy(&sema, semaphore, sizeof(semaphore_t));
    mach_port_t self = mach_task_self();
    const bool ok = semaphore_destroy(self, sema) == KERN_SUCCESS;
#endif
    MD_ASSERT(ok);
    (void)ok;
}

void md_semaphore_aquire(md_semaphore_t* semaphore) {
#if MD_PLATFORM_WINDOWS
    const bool ok = WaitForSingleObjectEx((HANDLE)semaphore->_data[0], INFINITE, FALSE) == WAIT_OBJECT_0;
#elif MD_PLATFORM_LINUX
    // A signal interrupts the wait, which is then waited again
    int res;
    while ((res = sem_wait((sem_t*)semaphore)) != 0 && errno == EINTR) {}
    const bool ok = res == 0;
#elif MD_PLATFORM_OSX
    semaphore_t sema;
    md_memcpy(&sema, semaphore, sizeof(semaphore_t));
    const bool ok = semaphore_wait(sema) == KERN_SUCCESS;
#endif
    MD_ASSERT(ok);
    (void)ok;
}

bool md_semaphore_try_aquire(md_semaphore_t* semaphore) {
#if MD_PLATFORM_WINDOWS
    return WaitForSingleObjectEx((HANDLE)semaphore->_data[0], 0, FALSE) == WAIT_OBJECT_0;
#elif MD_PLATFORM_LINUX
    return sem_trywait((sem_t*)semaphore) == 0;
#elif MD_PLATFORM_OSX
    semaphore_t sema;
    md_memcpy(&sema, semaphore, sizeof(semaphore_t));
    mach_timespec_t mts;
    mts.tv_sec = 0;
    mts.tv_nsec = 0;
    return semaphore_timedwait(sema, mts) == KERN_SUCCESS;
#endif
}

bool md_semaphore_query_count(md_semaphore_t* semaphore, size_t* count) {
    MD_ASSERT(semaphore);
    MD_ASSERT(count);
#if MD_PLATFORM_WINDOWS
    HMODULE hntdll = GetModuleHandle("ntdll.dll");
    if (hntdll) {
        _NtQuerySemaphore NtQuerySemaphore = (_NtQuerySemaphore)GetProcAddress(hntdll, "NtQuerySemaphore");
        if (NtQuerySemaphore) {
            SEMAPHORE_BASIC_INFORMATION basic_info = {0};
            NTSTATUS status = NtQuerySemaphore((HANDLE)semaphore->_data[0], 0 /*SemaphoreBasicInformation*/,  &basic_info, sizeof (SEMAPHORE_BASIC_INFORMATION), NULL);
            if (status == ERROR_SUCCESS) {
                *count = basic_info.CurrentCount;
                return true;
            }
        }
    }
    return false;
#elif MD_PLATFORM_LINUX
    int val;
    if (sem_getvalue((sem_t*)semaphore, &val) != 0) {
        MD_LOG_ERROR("Failed to query semaphore value");
        return false;
	}
    *count = (size_t)val;
	return true;
#elif MD_PLATFORM_OSX
    (void)semaphore;
    (void)count;
    // Not supported
    return false;
#endif
}

void md_semaphore_release(md_semaphore_t* semaphore) {
#if MD_PLATFORM_WINDOWS
    const bool ok = ReleaseSemaphore((HANDLE)semaphore->_data[0], 1, NULL);
#elif MD_PLATFORM_LINUX
    const bool ok = sem_post((sem_t*)semaphore) == 0;
#elif MD_PLATFORM_OSX
    semaphore_t sema;
    md_memcpy(&sema, semaphore, sizeof(semaphore_t));
    const bool ok = semaphore_signal(sema) == KERN_SUCCESS;
#endif
    MD_ASSERT(ok);
    (void)ok;
}

// Common high level Semaphore operations

md_semaphore_t md_semaphore_create(size_t initial_count) {
    md_semaphore_t semaphore;
    md_semaphore_init(&semaphore, initial_count);
    return semaphore;
}

bool md_semaphore_try_aquire_n(md_semaphore_t* semaphore, size_t count) {
    MD_ASSERT(count > 0);
    size_t aquired_count = 0;
    for (size_t i = 0; i < count; ++i) {
        if (!md_semaphore_try_aquire(semaphore)) {
            break;
        }
        aquired_count += 1;
    }
    if (aquired_count == count) {
        return true;
    }
    // If we did not manage to aquire the sufficient count, we release it again.
    md_semaphore_release_n(semaphore, aquired_count);
    return false;
}

void md_semaphore_release_n(md_semaphore_t* semaphore, size_t count) {
    if (count == 0) return;
#if MD_PLATFORM_WINDOWS
    const bool ok = ReleaseSemaphore((HANDLE)semaphore->_data[0], (LONG)count, NULL);
    MD_ASSERT(ok);
    (void)ok;
#else
    for (size_t i = 0; i < count; ++i) {
        md_semaphore_release(semaphore);
    }
#endif
}

// Returns system information such as core counts and RAM. See md_os_info_t in header.
bool md_os_sys_info_query(md_os_sys_info_t* info) {
    if (!info) return false;
    md_memset(info, 0, sizeof(md_os_sys_info_t));

#if MD_PLATFORM_WINDOWS

    // ---------------------------
    // Logical cores
    // ---------------------------
    SYSTEM_INFO sysinfo;
    GetSystemInfo(&sysinfo);
    info->num_virtual_cores = (int)sysinfo.dwNumberOfProcessors;

    // ---------------------------
    // Physical cores (robust)
    // ---------------------------
    DWORD len = 0;
    PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX buffer = NULL;

    // Query required size
    if (!GetLogicalProcessorInformationEx(RelationProcessorCore, NULL, &len) &&
        GetLastError() != ERROR_INSUFFICIENT_BUFFER) {
        info->num_physical_cores = info->num_virtual_cores;
    } else {
        md_temp_scope_t temp_scope = md_temp_begin();
        buffer = (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX)md_temp_alloc(temp_scope, len);

        if (buffer && GetLogicalProcessorInformationEx(RelationProcessorCore, buffer, &len)) {
            DWORD offset = 0;
            int physical = 0;

            while (offset < len) {
                PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX ptr =
                    (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX)((uint8_t*)buffer + offset);

                if (ptr->Relationship == RelationProcessorCore) {
                    physical++;
                }

                offset += ptr->Size;
            }

            info->num_physical_cores = physical > 0 ? physical : info->num_virtual_cores;
        } else {
            info->num_physical_cores = info->num_virtual_cores;
        }

        md_temp_end(temp_scope);
    }

    info->physical_ram_bytes = md_os_physical_ram();
    return true;

#elif MD_PLATFORM_OSX

    // ---------------------------
    // macOS (correct & simple)
    // ---------------------------
    int logical = 0;
    int physical = 0;
    size_t size = sizeof(int);

    if (sysctlbyname("hw.logicalcpu", &logical, &size, NULL, 0) != 0) {
        logical = 1;
    }

    size = sizeof(int);
    if (sysctlbyname("hw.physicalcpu", &physical, &size, NULL, 0) != 0) {
        physical = logical;
    }

    info->num_virtual_cores = logical;
    info->num_physical_cores = physical;
    info->physical_ram_bytes = md_os_physical_ram();
    return true;

#elif MD_PLATFORM_UNIX

    // ---------------------------
    // Linux / generic UNIX
    // ---------------------------
    int logical = (int)sysconf(_SC_NPROCESSORS_ONLN);
    info->num_virtual_cores = logical > 0 ? logical : 1;

#if defined(__linux__)

    // Count unique (physical id, core id) pairs
    FILE* f = fopen("/proc/cpuinfo", "r");
    if (f) {
        typedef struct { int phys_id; int core_id; } core_pair_t;
        core_pair_t cores[512];
        int core_count = 0;

        int phys_id = -1;
        int core_id = -1;

        char line[256];

        while (fgets(line, sizeof(line), f)) {
            if (strncmp(line, "physical id", 11) == 0) {
                sscanf(line, "physical id : %d", &phys_id);
            } else if (strncmp(line, "core id", 7) == 0) {
                sscanf(line, "core id : %d", &core_id);
            } else if (line[0] == '\n') {
                if (phys_id >= 0 && core_id >= 0) {
                    bool found = false;
                    for (int i = 0; i < core_count; ++i) {
                        if (cores[i].phys_id == phys_id &&
                            cores[i].core_id == core_id) {
                            found = true;
                            break;
                        }
                    }

                    if (!found && core_count < (int)MD_COUNTOF(cores)) {
                        cores[core_count++] = (core_pair_t){phys_id, core_id};
                    }
                }
                phys_id = core_id = -1;
            }
        }

        fclose(f);

        info->num_physical_cores = core_count > 0 ? core_count : info->num_virtual_cores;
    } else {
        info->num_physical_cores = info->num_virtual_cores;
    }

#else
    info->num_physical_cores = info->num_virtual_cores;
#endif

    info->physical_ram_bytes = md_os_physical_ram();
    return true;

#else
    MD_ASSERT(false);
    return false;
#endif
}
