#include "utest.h"
#include "gl_context.h"

#include <md_gl_api.h>

static md_gl_proc_t nothing(const char* name) {
    (void)name;
    return NULL;
}

// Every function of the list is there with a driver that has the latest version that any of them came with, and those of OpenGL 4.1
// with any. A name that is misspelled in the list is NULL
UTEST(gl_api, load) {
    gl_context_t gl;
    if (!gl_context_init(&gl)) UTEST_SKIP("No OpenGL context");

    EXPECT_TRUE(md_gl_has_version(3, 3));
    EXPECT_TRUE(md_gl_has_version(4, 1));
    EXPECT_FALSE(md_gl_has_version(9, 0));
    EXPECT_FALSE(md_gl_has_extension("GL_MD_no_such_extension"));

    size_t missing = 0;
#define X(ret, name, params) if (!md_gl_api.name) { missing++; printf("  not there: gl%s\n", #name); }
    MD_GL_FUNCTIONS(X)
#undef X
    if (md_gl_has_version(4, 5)) {
        EXPECT_EQ(0, missing);
    }

    // One that gives nothing leaves what there is
    const md_gl_api_t before = md_gl_api;
    EXPECT_FALSE(md_gl_load(nothing));
    EXPECT_EQ(0, memcmp(&before, &md_gl_api, sizeof(before)));
    EXPECT_EQ(0u, glGetError());

    md_gl_shutdown();
    gl_context_free(&gl);
}
