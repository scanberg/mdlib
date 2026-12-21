#include <core/md_base64.h>
#include <core/md_log.h>
#include <stdint.h>

#ifndef NULL
#define NULL 0
#endif

// Base implementation from here: https://www.mycplus.com/source-code/c-source-code/base64-encode-decode/
// Modified interface to avoid malloc
// Modified decode table to avoid malloc and also check for invalid characters

static const char encoding_table[64] = { 
    'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H',
    'I', 'J', 'K', 'L', 'M', 'N', 'O', 'P',
    'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X',
    'Y', 'Z', 'a', 'b', 'c', 'd', 'e', 'f',
    'g', 'h', 'i', 'j', 'k', 'l', 'm', 'n',
    'o', 'p', 'q', 'r', 's', 't', 'u', 'v',
    'w', 'x', 'y', 'z', '0', '1', '2', '3',
    '4', '5', '6', '7', '8', '9', '+', '/'};

static const signed char decoding_table[] = {
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 62, -1, 62, -1, 63,
    52, 53, 54, 55, 56, 57, 58, 59, 60, 61, -1, -1, -1,  0, -1, -1,
    -1,  0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14,
    15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, -1, -1, -1, -1, 63,
    -1, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40,
    41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, -1, -1, -1, -1, -1 };

static inline int decode_character(char c) {
    const unsigned char u = (unsigned char)c;
    return u < 128 ? decoding_table[u] : -1;
}

static int mod_table[] = {0, 2, 1};

// Gives the length in bytes of the encoded string which is required to be the minimum buffer size supplied as 'output' into base64_encode
size_t md_base64_encode_size_in_bytes(size_t input_length) {
    return 4 * ((input_length + 2) / 3);
}

// 
size_t md_base64_encode(char* output, const void* input, size_t input_length) {
    if (output == NULL) {
        MD_LOG_ERROR("Base64: Supplied output buffer was NULL");
        return 0;
    }

    if (input == NULL) {
        MD_LOG_ERROR("Base64: Supplied input buffer was NULL");
        return 0;
    }

    if (input_length == 0) {
        return 0;
    }

    const unsigned char* in_bytes = (const unsigned char*)input;

    for (size_t i = 0, j = 0; i < input_length;) {
        uint32_t a = i < input_length ? in_bytes[i++] : 0;
        uint32_t b = i < input_length ? in_bytes[i++] : 0;
        uint32_t c = i < input_length ? in_bytes[i++] : 0;

        uint32_t triple = (a << 16) + (b << 8) + c;

        output[j++] = encoding_table[(triple >> 18) & 0x3F];
        output[j++] = encoding_table[(triple >> 12) & 0x3F];
        output[j++] = encoding_table[(triple >>  6) & 0x3F];
        output[j++] = encoding_table[(triple >>  0) & 0x3F];
    }

    size_t output_length = md_base64_encode_size_in_bytes(input_length);

    // Fill up with empty
    for (int i = 0; i < mod_table[input_length % 3]; i++)
        output[output_length - 1 - i] = '=';

    return output_length;
}

// An upper bound of the decoded length, which is the minimum size of the buffer supplied as 'output' into base64_decode
size_t md_base64_decode_size_in_bytes(size_t input_length) {
    return (input_length / 4) * 3;
}

size_t md_base64_decode(void* output, const char *input, size_t input_length) {
    if (output == NULL) {
        MD_LOG_ERROR("Base64: Supplied output buffer was NULL");
        return 0;
    }

    if (input == NULL) {
        MD_LOG_ERROR("Base64: Supplied input buffer was NULL");
        return 0;
    }

    char* out_bytes = (char*)output;
    size_t output_length = 0;
    uint32_t triple = 0;    // The bits of the characters read of a group of four
    int num_read = 0;       // and how many they are, padding included
    int num_pad  = 0;

    // The length follows from the characters read, not from input_length, which counts the line breaks too
    for (size_t i = 0; i < input_length; ++i) {
        const char c = input[i];
        if (c == '\r' || c == '\n') continue;

        const int bits = decode_character(c);
        if (bits < 0) {
            MD_LOG_ERROR("Base64: Encountered invalid character in sequence.");
            return 0;
        }
        if (c == '=') {
            num_pad += 1;
        }
        // Padding fills the last one or two characters of the last group
        if ((c == '=' && num_read < 2) || (c != '=' && num_pad > 0)) {
            MD_LOG_ERROR("Base64: Encountered padding within the sequence.");
            return 0;
        }

        triple = (triple << 6) | (uint32_t)bits;
        num_read += 1;
        if (num_read == 4) {
            for (int k = 0; k < 3 - num_pad; ++k) {
                out_bytes[output_length++] = (char)((triple >> (16 - 8 * k)) & 0xFF);
            }
            triple = 0;
            num_read = 0;
        }
    }

    if (num_read != 0) {
        MD_LOG_ERROR("Base64: Failed to read and decode 4 consecutive bytes in input");
        return 0;
    }

    return output_length;
}
