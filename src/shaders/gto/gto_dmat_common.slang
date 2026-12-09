// gto_dmat_common.slang
// Reading a density matrix in tiles (md_gto_gpu_dmat, md_gto.c). Included by gto_common.slang.

#ifndef GTO_DMAT_COMMON_SLANG
#define GTO_DMAT_COMMON_SLANG

// A matrix in tiles (md_gto_gpu_dmat): AO a sits at tiled index tao[a], in tile tao[a] >> 4 of nt (tiles of 16). The
// tile pairs (I, J), I <= J, kept are entries of the pool (16 x 16 floats, row a, column c at 16 a + c), the others
// zero (no point has both AOs above the cutoff). Which entry, in two levels (md_gto.c, gto_dmat_index): map holds
// first one word per pair of blocks of 16 x 16 tiles (nb = ceil(nt / 16) per edge, block I >> 4 by J >> 4), the
// offset in map of that block pair's 256 words (row I & 15, column J & 15) or none, and after them those words, the
// entries or none. Linear in the tiles kept, where a table of every pair (nt^2 words) is 1 GB at 260k AOs.
#define GTO_DMAT_NONE 0xFFFFFFFFu

// The two levels apart, for a reader that keeps the first while its tile pairs stay in one block pair (the D form's
// staging): the block pair's word (its key in the index, gto_dmat_block_key), then the tile pair's entry from it
uint gto_dmat_block_key(uint nt, uint I, uint J) { return (I >> 4) * ((nt + 15u) >> 4) + (J >> 4); }
uint gto_dmat_in_block(uint* map, uint top, uint I, uint J) {
    return top == GTO_DMAT_NONE ? GTO_DMAT_NONE : map[top + (I & 15u) * 16u + (J & 15u)];
}

// The entry of tile pair (I, J), I <= J, or GTO_DMAT_NONE
uint gto_dmat_entry(uint* map, uint nt, uint I, uint J) {
    return gto_dmat_in_block(map, map[gto_dmat_block_key(nt, I, J)], I, J);
}

// Element (i, j)
float gto_dmat_at(uint* tao, uint* map, float* tiles, uint nt, uint i, uint j) {
    uint ti = tao[i], tj = tao[j];
    uint lo = min(ti, tj), hi = max(ti, tj);
    uint e = gto_dmat_entry(map, nt, lo >> 4, hi >> 4);
    return e == GTO_DMAT_NONE ? 0.0f : tiles[e * 256u + (lo & 15u) * 16u + (hi & 15u)];
}

#endif
