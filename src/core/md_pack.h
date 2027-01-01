#pragma once

// Numbers as whole multiples of one step, in blocks of which each has as many bits as its largest needs. For what has one error that is small enough
// everywhere, and is far from as large everywhere: coefficients of orbitals, and density matrices. A number comes back to within half a step.
//
// As words: a byte for each block, how many bits (0: all of it is 0) its numbers have, four to a word from the lowest on, and then the numbers, one after
// another from the lowest bit of a word on, in two's complement. Nothing else is in them: count, block and step are for the caller to keep.

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

// How many words these become. The last block may have fewer than block numbers. 0: there are none, or one is not finite or of 2^30 steps or more
size_t md_pack_size(const double* values, size_t count, size_t block, double step);

// out: [md_pack_size], which has to have been more than 0. Steps that are a power of two are exact in what comes back
void md_pack(uint32_t* out, const double* values, size_t count, size_t block, double step);

// False: the words are not as many as these would be, out is then not written
bool md_unpack(double* out, size_t count, size_t block, double step, const uint32_t* words, size_t num_words);

#ifdef __cplusplus
}
#endif
