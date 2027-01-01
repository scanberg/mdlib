// gto_dmat_common.slang
// Reading a density matrix in tiles (md_gto_gpu_dmat, md_gto.c). Included by gto_common.slang.

#ifndef GTO_DMAT_COMMON_SLANG
#define GTO_DMAT_COMMON_SLANG

// A matrix in tiles (md_gto_gpu_dmat): AO a sits at tiled index tao[a], in tile tao[a] >> 4 of nt (tiles of 16). The
// tile pairs (I, J), I <= J, kept are entries of the pool (16 x 16 floats, row a, column c at 16 a + c), the others
// zero (no point has both AOs above the cutoff). Which entry, the index map, in one of two formats (fmt, md_gto.c,
// gto_dmat_index):
//   0  a table of every tile pair: map[I nt + J]. One read, and a warp's reads of a row are consecutive words. nt^2
//      words: for up to 65536 AOs (64 MB), where it is the faster.
//   1  two levels: first one word per pair of blocks of 16 x 16 tiles (nb = ceil(nt / 16) per edge, block I >> 4 by
//      J >> 4), the offset in map of that block pair's 256 words (row I & 15, column J & 15) or none, then those
//      words. Linear in the tiles kept: past 65536 AOs (the table 1 GB at 263k AOs). Two dependent reads; on a GTX
//      1060 8-9% slower at the protein's 9636 AOs, where the table was in cache, 1-4% on an M4 Pro.
#define GTO_DMAT_NONE 0xFFFFFFFFu
#define GTO_DMAT_TABLE  0u
#define GTO_DMAT_LEVELS 1u

// The entry of tile pair (I, J), I <= J, or GTO_DMAT_NONE (fmt uniform: the branch costs nothing)
uint gto_dmat_entry(MdPtr<uint> map, uint nt, uint fmt, uint I, uint J) {
    if (fmt == GTO_DMAT_TABLE) return map[I * nt + J];
    uint t = map[(I >> 4) * ((nt + 15u) >> 4) + (J >> 4)];
    return t == GTO_DMAT_NONE ? GTO_DMAT_NONE : map[t + (I & 15u) * 16u + (J & 15u)];
}

// Element (i, j)
float gto_dmat_at(MdPtr<uint> tao, MdPtr<uint> map, MdPtr<float> tiles, uint nt, uint fmt, uint i, uint j) {
    uint ti = tao[i], tj = tao[j];
    uint lo = min(ti, tj), hi = max(ti, tj);
    uint e = gto_dmat_entry(map, nt, fmt, lo >> 4, hi >> 4);
    return e == GTO_DMAT_NONE ? 0.0f : tiles[e * 256u + (lo & 15u) * 16u + (hi & 15u)];
}

#endif
