#include "utest.h"
#include <core/md_allocator.h>
#include <core/md_base64.h>
#include <core/md_common.h>

#include <string.h>
#include <stdint.h>

UTEST(base64, encode_decode) {
    const char* input[] = {
        "ñ",
        "This is a test string with some bogus...",
        "1",
        "FOUR"
    };

    const char* ref_enc[] = {
        "w7E=",
        "VGhpcyBpcyBhIHRlc3Qgc3RyaW5nIHdpdGggc29tZSBib2d1cy4uLg==",
        "MQ==",
        "Rk9VUg=="
    };

    char enc_buf[256];
    char dec_buf[256];

    for (int64_t i = 0; i < MD_COUNTOF(input); ++i) {
        int str_len = (int)strlen(input[i]);
        int enc_len = md_base64_encode(enc_buf, input[i], str_len);

        EXPECT_EQ(enc_len, strlen(ref_enc[i]));
        EXPECT_STRNEQ(ref_enc[i], enc_buf, enc_len);

        int dec_len = md_base64_decode(dec_buf, enc_buf, enc_len);
        EXPECT_EQ(str_len, dec_len);
        EXPECT_STRNEQ(input[i], dec_buf, str_len);
    }
}

UTEST(base64, enc_with_new_line) {
    const char input[] = "This is a test string with some bogus...";
    const char ref_enc[] = "VGhpcyBpcyBhIHRlc3Qgc3RyaW5nIHdpdGggc29tZSBib2d1cy4uLg==";

    char enc_buf[256];
    char dec_buf[256];

    int input_len = sizeof(input)-1;
    int enc_len = md_base64_encode(enc_buf, input, input_len);

    EXPECT_EQ(enc_len, strlen(ref_enc));
    EXPECT_STRNEQ(ref_enc, enc_buf, enc_len);

    char enc_with_newline[256];
    int enc_with_newline_len = snprintf(enc_with_newline, sizeof(enc_with_newline), "%.*s\r\n%.*s", 30, enc_buf, enc_len - 30, enc_buf + 30);

    int dec_len = md_base64_decode(dec_buf, enc_with_newline, enc_with_newline_len);
    EXPECT_EQ(input_len, dec_len);
    EXPECT_STRNEQ(input, dec_buf, dec_len);
}

UTEST(base64, not_multiple_of_four) {
    const char enc[] = "VGhpyBp";
    char dec_buf[256];
    int dec_len = md_base64_decode(dec_buf, enc, (int)strlen(enc));
    EXPECT_EQ(0, dec_len);
}

UTEST(base64, invalid_character) {
    const char enc[] = "VGhpcyBp!ÅÄÖ";
    char dec_buf[256];
    int dec_len = md_base64_decode(dec_buf, enc, (int)strlen(enc));
    EXPECT_EQ(0, dec_len);
}

// Line breaks count for nothing, however many they are and wherever they are: as MIME (every 76 characters) and PEM (every
// 64) have them, with a trailing one, and between any two characters
UTEST(base64, line_breaks) {
    char raw[256], enc[512], text[2048], dec[512];
    for (size_t i = 0; i < sizeof(raw); ++i) raw[i] = (char)(i * 37 + 11);

    static const char* breaks[] = {"\n", "\r\n"};
    static const size_t widths[] = {1, 3, 4, 5, 64, 76};
    for (size_t len = 1; len <= sizeof(raw); len += (len < 8) ? 1 : 31) {
        const size_t enc_len = md_base64_encode(enc, raw, len);
        for (size_t b = 0; b < MD_COUNTOF(breaks); ++b) {
            for (size_t w = 0; w < MD_COUNTOF(widths); ++w) {
                size_t n = 0;
                for (size_t i = 0; i < enc_len; ++i) {
                    text[n++] = enc[i];
                    if ((i + 1) % widths[w] == 0 || i + 1 == enc_len) {
                        for (const char* c = breaks[b]; *c; ++c) text[n++] = *c;
                    }
                }
                memset(dec, 0x5A, sizeof(dec));
                ASSERT_EQ(len, md_base64_decode(dec, text, n));
                EXPECT_EQ(0, memcmp(raw, dec, len));
                EXPECT_EQ(0x5A, dec[len]);      // nothing written past the end
                EXPECT_GE(md_base64_decode_size_in_bytes(n), len);
            }
        }
    }
    EXPECT_EQ(0u, md_base64_decode(dec, "\r\n", 2));
    EXPECT_EQ(0u, md_base64_decode(dec, "", 0));
}

// What is not Base64 gives nothing: a character of another alphabet, of 8 bits included, and padding that is not at the end
UTEST(base64, refused) {
    static const char* inputs[] = {"A", "AB", "ABC", "ABCDE", "AB!D", "AB D", "\xC3\x84\xC3\x96", "ABC\xC1", "=ABC", "A=BC", "AB=C", "A===", "====", "AB==CDEF", "ABCD="};
    char dec[64];
    for (size_t i = 0; i < MD_COUNTOF(inputs); ++i) {
        const size_t len = md_base64_decode(dec, inputs[i], strlen(inputs[i]));
        if (len) printf("'%s' was decoded\n", inputs[i]);
        EXPECT_EQ(0u, len);
    }
}
