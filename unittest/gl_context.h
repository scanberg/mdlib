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

#else

typedef struct gl_context_t { int none; } gl_context_t;

static void gl_context_free(gl_context_t* gl) { (void)gl; }
static bool gl_context_init(gl_context_t* gl) { (void)gl; return false; }

#endif
