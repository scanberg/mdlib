#include "utest.h"

#include <core/md_colormap.h>
#include <core/md_common.h>

#include <math.h>
#include <string.h>

#define RGB(r, g, b) (0xFF000000u | ((uint32_t)(b) << 16) | ((uint32_t)(g) << 8) | (uint32_t)(r))

UTEST(colormap, names) {
    for (int i = 0; i < MD_COLORMAP_COUNT; ++i) {
        const char* name = md_colormap_name((md_colormap_t)i);
        EXPECT_GT(strlen(name), 0);
        EXPECT_EQ(i, (int)md_colormap_from_name((md_str_t){name, strlen(name)}));
    }
    EXPECT_EQ(MD_COLORMAP_VIRIDIS, md_colormap_from_name(MD_STR_LIT("viridis")));
    EXPECT_EQ(MD_COLORMAP_RDBU,    md_colormap_from_name(MD_STR_LIT("rdbu")));
    EXPECT_EQ(MD_COLORMAP_NONE,    md_colormap_from_name(MD_STR_LIT("virid")));
    EXPECT_EQ(MD_COLORMAP_NONE,    md_colormap_from_name(MD_STR_LIT("viridis2")));
    EXPECT_EQ(MD_COLORMAP_NONE,    md_colormap_from_name(MD_STR_LIT("")));
    EXPECT_STREQ("", md_colormap_name(MD_COLORMAP_NONE));
    EXPECT_STREQ("", md_colormap_name(MD_COLORMAP_COUNT));
}

UTEST(colormap, ends_and_middle) {
    EXPECT_EQ(RGB( 68,   1,  84), md_colormap_sample(MD_COLORMAP_VIRIDIS, 0.0f));
    EXPECT_EQ(RGB( 33, 145, 140), md_colormap_sample(MD_COLORMAP_VIRIDIS, 0.5f));
    EXPECT_EQ(RGB(253, 231,  37), md_colormap_sample(MD_COLORMAP_VIRIDIS, 1.0f));

    // Red below, blue above, light in the middle
    EXPECT_EQ(RGB(103,   0,  31), md_colormap_sample(MD_COLORMAP_RDBU, 0.0f));
    EXPECT_EQ(RGB(247, 247, 247), md_colormap_sample(MD_COLORMAP_RDBU, 0.5f));
    EXPECT_EQ(RGB(  5,  48,  97), md_colormap_sample(MD_COLORMAP_RDBU, 1.0f));

    // Clamped
    for (int i = 0; i < MD_COLORMAP_COUNT; ++i) {
        const md_colormap_t map = (md_colormap_t)i;
        EXPECT_EQ(md_colormap_sample(map, 0.0f), md_colormap_sample(map, -3.0f));
        EXPECT_EQ(md_colormap_sample(map, 1.0f), md_colormap_sample(map,  3.0f));
        EXPECT_EQ(md_colormap_sample(map, 0.0f), md_colormap_sample(map, -INFINITY));
        EXPECT_EQ(md_colormap_sample(map, 1.0f), md_colormap_sample(map,  INFINITY));
    }
}

// A continuous map has no jumps: from one of a thousand samples to the next, no channel changes by more than a few steps
UTEST(colormap, continuous) {
    for (int i = MD_COLORMAP_VIRIDIS; i < MD_COLORMAP_COUNT; ++i) {
        const md_colormap_t map = (md_colormap_t)i;
        EXPECT_FALSE(md_colormap_is_qualitative(map));
        uint32_t prev = md_colormap_sample(map, 0.0f);
        int largest = 0;
        for (int k = 1; k <= 1000; ++k) {
            const uint32_t color = md_colormap_sample(map, (float)k / 1000.0f);
            EXPECT_EQ(0xFFu, color >> 24);
            for (int c = 0; c < 24; c += 8) {
                const int d = abs((int)((color >> c) & 0xFF) - (int)((prev >> c) & 0xFF));
                largest = MD_MAX(largest, d);
            }
            prev = color;
        }
        EXPECT_LE(largest, 4);
    }
}

// Every color of a qualitative map has an equal part of the way, and there are no others
UTEST(colormap, qualitative) {
    const int num_colors[] = {10, 9, 9, 12};
    for (int i = MD_COLORMAP_DEEP; i <= MD_COLORMAP_PAIRED; ++i) {
        const md_colormap_t map = (md_colormap_t)i;
        EXPECT_TRUE(md_colormap_is_qualitative(map));
        const int n = num_colors[i];
        int changes = 0;
        for (int k = 0; k < n; ++k) {
            const uint32_t color = md_colormap_sample(map, ((float)k + 0.5f) / (float)n);
            EXPECT_EQ(color, md_colormap_sample(map, ((float)k + 0.1f) / (float)n));
            EXPECT_EQ(color, md_colormap_sample(map, ((float)k + 0.9f) / (float)n));
            if (k > 0 && color != md_colormap_sample(map, ((float)k - 0.5f) / (float)n)) changes += 1;
        }
        EXPECT_EQ(n - 1, changes);
    }
    EXPECT_FALSE(md_colormap_is_qualitative(MD_COLORMAP_NONE));
}

UTEST(colormap, no_value) {
    EXPECT_EQ(MD_COLOR_NO_VALUE, md_colormap_sample(MD_COLORMAP_VIRIDIS, NAN));
    EXPECT_EQ(MD_COLOR_NO_VALUE, md_colormap_sample(MD_COLORMAP_NONE,  0.5f));
    EXPECT_EQ(MD_COLOR_NO_VALUE, md_colormap_sample(MD_COLORMAP_COUNT, 0.5f));

    // Also in a range of no extent, where every value is in the middle
    const md_color_scale_t scale = {MD_COLORMAP_VIRIDIS, 1.0f, 1.0f};
    EXPECT_EQ(MD_COLOR_NO_VALUE, md_color_scale_color(&scale, NAN));
    EXPECT_EQ(md_colormap_sample(MD_COLORMAP_VIRIDIS, 0.5f), md_color_scale_color(&scale, 7.0f));
}

UTEST(colormap, write) {
    uint32_t colors[256];
    md_colormap_write(colors, MD_COUNTOF(colors), MD_COLORMAP_PLASMA);
    for (int i = 0; i < 256; ++i) {
        EXPECT_EQ(md_colormap_sample(MD_COLORMAP_PLASMA, (float)i / 255.0f), colors[i]);
    }
    md_colormap_write(colors, 1, MD_COLORMAP_PLASMA);
    EXPECT_EQ(md_colormap_sample(MD_COLORMAP_PLASMA, 0.0f), colors[0]);
    md_colormap_write(NULL, 0, MD_COLORMAP_PLASMA);
}

UTEST(color_scale, range) {
    md_color_scale_t scale = {MD_COLORMAP_RDBU, 0.0f, 0.0f};
    md_color_scale_set_range(&scale, -0.2f, 0.6f, false);
    EXPECT_EQ(-0.2f, scale.beg);
    EXPECT_EQ( 0.6f, scale.end);

    // Around zero, which has the middle color then
    md_color_scale_set_range(&scale, -0.2f, 0.6f, true);
    EXPECT_EQ(-0.6f, scale.beg);
    EXPECT_EQ( 0.6f, scale.end);
    EXPECT_EQ(RGB(247, 247, 247), md_color_scale_color(&scale, 0.0f));
    md_color_scale_set_range(&scale, -0.9f, 0.6f, true);
    EXPECT_EQ(-0.9f, scale.beg);
    EXPECT_EQ( 0.9f, scale.end);
}

UTEST(color_scale, param) {
    md_color_scale_t scale = {MD_COLORMAP_VIRIDIS, -1.0f, 1.0f};
    EXPECT_NEAR(0.0f,  md_color_scale_param(&scale, -1.0f), 1e-6f);
    EXPECT_NEAR(0.75f, md_color_scale_param(&scale,  0.5f), 1e-6f);
    EXPECT_EQ(0.0f, md_color_scale_param(&scale, -7.0f));
    EXPECT_EQ(1.0f, md_color_scale_param(&scale,  7.0f));
    EXPECT_TRUE(isnan(md_color_scale_param(&scale, NAN)));

    // Small values are values
    scale.beg = 0.0f;
    scale.end = 1e-5f;
    EXPECT_NEAR(0.5f, md_color_scale_param(&scale, 5e-6f), 1e-4f);

    // Backwards reverses the map
    scale.beg = 1.0f;
    scale.end = 0.0f;
    EXPECT_NEAR(0.25f, md_color_scale_param(&scale, 0.75f), 1e-6f);
    EXPECT_EQ(md_colormap_sample(MD_COLORMAP_VIRIDIS, 1.0f), md_color_scale_color(&scale, 0.0f));
}
