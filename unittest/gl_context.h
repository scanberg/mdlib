#pragma once

// An OpenGL 4.1 core context without a window that is seen, for the tests that draw. False where there is none to be had: no display,
// no driver, or a system that this has nothing for yet. What draws is skipped then (UTEST_SKIP)

#include <stdbool.h>

#include <md_gl.h>

#if defined(_WIN32)

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#if defined(_MSC_VER)
#pragma comment(lib, "opengl32.lib")
#pragma comment(lib, "gdi32.lib")
#pragma comment(lib, "user32.lib")
#endif

typedef struct gl_context_t {
    HWND  window;
    HDC   dc;
    HGLRC rc;
} gl_context_t;

static void gl_context_free(gl_context_t* gl) {
    wglMakeCurrent(NULL, NULL);
    if (gl->rc) wglDeleteContext(gl->rc);
    if (gl->window) {
        if (gl->dc) ReleaseDC(gl->window, gl->dc);
        DestroyWindow(gl->window);
    }
    *gl = (gl_context_t){0};
}

static bool gl_context_init(gl_context_t* gl) {
    typedef HGLRC (WINAPI *create_fn)(HDC, HGLRC, const int*);
    *gl = (gl_context_t){0};
    gl->window = CreateWindowExA(0, "STATIC", "", WS_POPUP, 0, 0, 16, 16, NULL, NULL, GetModuleHandleA(NULL), NULL);
    gl->dc = gl->window ? GetDC(gl->window) : NULL;
    const PIXELFORMATDESCRIPTOR format = {.nSize = sizeof(format), .nVersion = 1, .dwFlags = PFD_DRAW_TO_WINDOW | PFD_SUPPORT_OPENGL, .cColorBits = 32};
    const int index = gl->dc ? ChoosePixelFormat(gl->dc, &format) : 0;
    // The function that makes one of a version is only to be had with another that is current
    HGLRC any = index && SetPixelFormat(gl->dc, index, &format) ? wglCreateContext(gl->dc) : NULL;
    if (any && wglMakeCurrent(gl->dc, any)) {
        const int attributes[] = {0x2091, 4, 0x2092, 1, 0x9126, 1, 0};     // Major and minor version, the core profile
        const create_fn create = (create_fn)(void*)wglGetProcAddress("wglCreateContextAttribsARB");
        gl->rc = create ? create(gl->dc, NULL, attributes) : NULL;
    }
    wglMakeCurrent(NULL, NULL);
    if (any) wglDeleteContext(any);
    if (gl->rc && wglMakeCurrent(gl->dc, gl->rc) && md_gl_initialize()) return true;
    gl_context_free(gl);
    return false;
}

#elif defined(__linux__)

// EGL without a surface, which needs no display. Without its headers, which are seldom there
#include <dlfcn.h>

typedef struct gl_context_t {
    void*    lib;
    void*    display;
    void*    context;
    unsigned (*make_current)(void*, void*, void*, void*);
    unsigned (*destroy)(void*, void*);
} gl_context_t;

static void gl_context_free(gl_context_t* gl) {
    if (gl->context) {
        gl->make_current(gl->display, NULL, NULL, NULL);
        gl->destroy(gl->display, gl->context);
    }
    if (gl->lib) dlclose(gl->lib);
    *gl = (gl_context_t){0};
}

static bool gl_context_init(gl_context_t* gl) {
    void*    (*address)(const char*);
    void*    (*display)(unsigned, void*, const int*);
    unsigned (*initialize)(void*, int*, int*);
    unsigned (*bind)(unsigned);
    void*    (*create)(void*, void*, void*, const int*);
    *gl = (gl_context_t){.lib = dlopen("libEGL.so.1", RTLD_LAZY | RTLD_LOCAL)};
    if (!gl->lib) return false;
    *(void**)&address          = dlsym(gl->lib, "eglGetProcAddress");
    *(void**)&initialize       = dlsym(gl->lib, "eglInitialize");
    *(void**)&bind             = dlsym(gl->lib, "eglBindAPI");
    *(void**)&create           = dlsym(gl->lib, "eglCreateContext");
    *(void**)&gl->make_current = dlsym(gl->lib, "eglMakeCurrent");
    *(void**)&gl->destroy      = dlsym(gl->lib, "eglDestroyContext");
    *(void**)&display          = address ? address("eglGetPlatformDisplayEXT") : NULL;
    gl->display = display ? display(0x31DD, NULL, NULL) : NULL;             // EGL_PLATFORM_SURFACELESS_MESA
    if (gl->display && initialize(gl->display, NULL, NULL) && bind(0x30A2)) {
        const int attributes[] = {0x3098, 4, 0x30FB, 1, 0x30FD, 1, 0x3038}; // Major and minor version, the core profile
        gl->context = create(gl->display, NULL, NULL, attributes);
        if (gl->context && gl->make_current(gl->display, NULL, NULL, gl->context) && md_gl_initialize()) return true;
    }
    gl_context_free(gl);
    return false;
}

#else

typedef struct gl_context_t { int none; } gl_context_t;

static void gl_context_free(gl_context_t* gl) { (void)gl; }
static bool gl_context_init(gl_context_t* gl) { (void)gl; return false; }

#endif
