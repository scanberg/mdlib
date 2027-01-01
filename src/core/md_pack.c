#include <core/md_pack.h>

#include <core/md_common.h>

#include <math.h>
#include <string.h>

// Bits of the numbers of a block in two's complement, or -1 where one is too large
static int block_bits(const double* v, size_t n, double per_step) {
    double most = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double x = fabs(v[i]) * per_step;
        if (!(x < 1073741823.0)) return -1;
        most = MD_MAX(most, x);
    }
    const uint32_t q = (uint32_t)lrint(most);
    return q ? 33 - (int)md_clz32(q) : 0;
}

size_t md_pack_size(const double* values, size_t count, size_t block, double step) {
    if (!values || block == 0 || !(step > 0.0)) return 0;
    uint64_t bits = 0;
    for (size_t i = 0; i < count; i += block) {
        const size_t n = MD_MIN(block, count - i);
        const int b = block_bits(values + i, n, 1.0 / step);
        if (b < 0) return 0;
        bits += (uint64_t)b * n;
    }
    return MD_DIV_UP(MD_DIV_UP(count, block), 4) + (size_t)MD_DIV_UP(bits, 32);
}

void md_pack(uint32_t* out, const double* values, size_t count, size_t block, double step) {
    const size_t num_blocks = MD_DIV_UP(count, block);
    const double per_step = 1.0 / step;
    uint32_t* to = out + MD_DIV_UP(num_blocks, 4);
    memset(out, 0, MD_DIV_UP(num_blocks, 4) * sizeof(uint32_t));
    uint64_t held = 0;
    uint32_t have = 0;
    for (size_t k = 0; k < num_blocks; ++k) {
        const size_t first = k * block, end = MD_MIN(first + block, count);
        const int b = block_bits(values + first, end - first, per_step);
        MD_ASSERT(b >= 0);
        out[k / 4] |= (uint32_t)b << (k % 4 * 8);
        const uint32_t mask = (uint32_t)((1ull << b) - 1);
        for (size_t i = first; b && i < end; ++i) {
            held |= (uint64_t)((uint32_t)(int32_t)lrint(values[i] * per_step) & mask) << have;
            have += (uint32_t)b;
            if (have >= 32) {
                *to++ = (uint32_t)held;
                held >>= 32;
                have -= 32;
            }
        }
    }
    if (have) *to = (uint32_t)held;
}

bool md_unpack(double* out, size_t count, size_t block, double step, const uint32_t* words, size_t num_words) {
    if (!out || !words || block == 0 || !(step > 0.0)) return false;
    const size_t num_blocks = MD_DIV_UP(count, block), head = MD_DIV_UP(num_blocks, 4);
    if (num_words < head) return false;
    uint64_t bits = 0;
    for (size_t k = 0; k < num_blocks; ++k) {
        const uint32_t b = words[k / 4] >> (k % 4 * 8) & 255u;
        if (b > 31) return false;
        bits += (uint64_t)b * (MD_MIN((k + 1) * block, count) - k * block);
    }
    if (num_words != head + MD_DIV_UP(bits, 32)) return false;
    const uint32_t* from = words + head;
    uint64_t held = 0;
    uint32_t have = 0;
    for (size_t k = 0; k < num_blocks; ++k) {
        const size_t first = k * block, end = MD_MIN(first + block, count);
        const uint32_t b = words[k / 4] >> (k % 4 * 8) & 255u;
        if (b == 0) {
            memset(out + first, 0, (end - first) * sizeof(double));
            continue;
        }
        const uint32_t mask = (uint32_t)((1ull << b) - 1), sign = 1u << (b - 1);
        for (size_t i = first; i < end; ++i) {
            if (have < b) {
                held |= (uint64_t)*from++ << have;
                have += 32;
            }
            const uint32_t q = (uint32_t)held & mask;
            out[i] = (double)((int32_t)(q ^ sign) - (int32_t)sign) * step;
            held >>= b;
            have -= b;
        }
    }
    return true;
}
