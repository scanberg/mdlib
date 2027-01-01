#pragma once

#include <stddef.h>
#include <stdbool.h>

// Fourier transforms of single precision, written with the vector types of md_simd.h.
//
// Conventions
// - Forward transforms use the kernel exp(-2*pi*i*j*k/N) and are NOT normalized.
// - Complex data is stored interleaved (re, im).
// - Plans are immutable after creation and can be shared between threads, scratch buffers can not.
//
// Lengths are 2^a * 3^b * 5^c, odd ones and 1 included. Use md_fft_valid_size to find the closest one.
// Buffers can have any alignment. Those of md_fft_alloc have the one that is the fastest.

#ifdef __cplusplus
extern "C" {
#endif

// Returns the smallest supported transform length >= n, or 0 if no int is one.
// real: an even one, of which nx/2 is the highest frequency there is. An odd length has none right there.
int md_fft_valid_size(int n, bool real);

// 64 byte aligned heap allocations. NULL if there is no memory for it
void* md_fft_alloc(size_t bytes);
void  md_fft_free(void* ptr);

typedef struct md_fft_2d_t md_fft_2d_t;

// 2D real to complex transform of a nx * ny real field, stored row major with x as the fastest dimension.
// NULL if one of the lengths is not supported.
md_fft_2d_t* md_fft_2d_create(int nx, int ny);
void         md_fft_2d_destroy(md_fft_2d_t* fft);

// Number of floats required for the scratch buffer passed to md_fft_2d_r2c
size_t md_fft_2d_scratch_size(const md_fft_2d_t* fft);

// Forward 2D real to complex transform
// in:      nx * ny real values (row major, x fastest). Not modified.
// out:     (nx/2 + 1) * ny complex values (interleaved), row major with kx fastest:
//          out[2 * (ky * (nx/2+1) + kx) + 0] = Re, [.. + 1] = Im
//          ky follows standard FFT ordering (ky > ny/2 represent negative frequencies ky - ny).
// kx_count: Only columns kx < kx_count are computed (the rest are left as they are).
//          Pass 0 or (nx/2+1) to compute all columns. Useful when only a low frequency disk is required.
// scratch: md_fft_2d_scratch_size(fft) floats.
void md_fft_2d_r2c(const md_fft_2d_t* fft, const float* in, float* out, int kx_count, float* scratch);

#ifdef __cplusplus
}
#endif
