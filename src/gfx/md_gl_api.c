#include <md_gl_api.h>

#include <core/md_common.h>
#include <core/md_platform.h>

#include <string.h>

#if MD_PLATFORM_WINDOWS
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

md_gl_api_t md_gl_api;

static int version_major = 0;
static int version_minor = 0;

static const char* const names[] = {
#define X(ret, name, params) "gl" #name,
    MD_GL_FUNCTIONS(X)
#undef X
};

// They are written to it as an array
MD_STATIC_ASSERT(sizeof(md_gl_api_t) == MD_COUNTOF(names) * sizeof(md_gl_proc_t), "md_gl_api_t has something else than functions");

// ### THE SYSTEM'S OWN ###

// The libraries stay loaded, as the functions are in use for as long as the program runs

#if MD_PLATFORM_WINDOWS

static HMODULE lib = NULL;
static PROC (WINAPI *wgl_get_proc)(LPCSTR) = NULL;

static bool system_open(void) {
    if (!lib) lib = LoadLibraryA("opengl32.dll");
    if (lib && !wgl_get_proc) wgl_get_proc = (PROC (WINAPI*)(LPCSTR))(void*)GetProcAddress(lib, "wglGetProcAddress");
    return wgl_get_proc != NULL;
}

// The driver gives what came after OpenGL 1.1, and the library has the rest. Some drivers say no by a small number, or -1
static md_gl_proc_t system_get_proc(const char* name) {
    const PROC proc = wgl_get_proc(name);
    const intptr_t value = (intptr_t)proc;
    if (value >= -1 && value <= 3) return (md_gl_proc_t)(void*)GetProcAddress(lib, name);
    return (md_gl_proc_t)(void*)proc;
}

#else

static void* lib = NULL;

static md_gl_proc_t find(void* in, const char* name) {
    md_gl_proc_t proc = NULL;
    void* const address = dlsym(in, name);
    memcpy(&proc, &address, sizeof(proc));
    return proc;
}

#if MD_PLATFORM_OSX

static bool system_open(void) {
    if (!lib) lib = dlopen("/System/Library/Frameworks/OpenGL.framework/OpenGL", RTLD_LAZY | RTLD_LOCAL);
    return lib != NULL;
}

static md_gl_proc_t system_get_proc(const char* name) {
    return find(lib, name);
}

#else

static md_gl_get_proc_t ask = NULL;     // eglGetProcAddress or glXGetProcAddressARB

static bool loaded(const char* name) {
    void* const handle = dlopen(name, RTLD_LAZY | RTLD_LOCAL | RTLD_NOLOAD);
    if (handle) dlclose(handle);
    return handle != NULL;
}

static void* open_any(const char* first, const char* second) {
    void* const handle = dlopen(first, RTLD_LAZY | RTLD_LOCAL);
    return handle ? handle : dlopen(second, RTLD_LAZY | RTLD_LOCAL);
}

// A context comes from EGL or from GLX, and the functions from libOpenGL, or from libGL where GLX is a part of that. What made the
// context is loaded, so that is what is asked.
static bool system_open(void) {
    if (lib && ask) return true;
    const bool egl = loaded("libEGL.so.1");
    const bool glx = loaded("libGLX.so.0");
    const bool old = loaded("libGL.so.1") && !egl && !glx;
    if (!lib) lib = old ? open_any("libGL.so.1", "libOpenGL.so.0") : open_any("libOpenGL.so.0", "libGL.so.1");
    if (!lib) return false;
    if (egl || !(glx || old)) {
        void* const from = dlopen("libEGL.so.1", RTLD_LAZY | RTLD_LOCAL);
        if (from) ask = (md_gl_get_proc_t)find(from, "eglGetProcAddress");
    }
    if (!ask) {
        void* const from = old ? lib : open_any("libGLX.so.0", "libGL.so.1");
        if (from) ask = (md_gl_get_proc_t)find(from, "glXGetProcAddressARB");
    }
    return ask != NULL;
}

// The library first: an EGL before 1.5 gives something for a function that it does not know
static md_gl_proc_t system_get_proc(const char* name) {
    const md_gl_proc_t proc = find(lib, name);
    return proc ? proc : ask(name);
}

#endif
#endif

// ### LOADING ###

bool md_gl_load(md_gl_get_proc_t get_proc) {
    if (!get_proc) {
        if (!system_open()) return false;
        get_proc = system_get_proc;
    }

    md_gl_proc_t procs[MD_COUNTOF(names)];
    for (size_t i = 0; i < MD_COUNTOF(names); ++i) procs[i] = get_proc(names[i]);
    md_gl_api_t api;
    memcpy(&api, procs, sizeof(api));
    if (!api.GetIntegerv) return false;

    GLint major = 0, minor = 0;
    api.GetIntegerv(GL_MAJOR_VERSION, &major);
    api.GetIntegerv(GL_MINOR_VERSION, &minor);
    if (major < 3) return false;

    md_gl_api     = api;
    version_major = major;
    version_minor = minor;
    return true;
}

bool md_gl_has_version(int major, int minor) {
    return version_major > major || (version_major == major && version_minor >= minor);
}

bool md_gl_has_extension(const char* name) {
    if (!glGetIntegerv || !glGetStringi) return false;
    GLint count = 0;
    glGetIntegerv(GL_NUM_EXTENSIONS, &count);
    for (GLint i = 0; i < count; ++i) {
        const char* extension = (const char*)glGetStringi(GL_EXTENSIONS, (GLuint)i);
        if (extension && strcmp(extension, name) == 0) return true;
    }
    return false;
}
