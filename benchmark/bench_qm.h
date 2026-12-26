#pragma once

// A quantum chemistry file (VeloxChem, Molden, TREXIO) as the benchmarks of densities take it

#include "bench.h"

#include <md_gto.h>
#include <md_system.h>

typedef struct bench_qm_t {
    struct md_allocator_i* arena;
    md_system_t       sys;
    md_system_state_t state;
    md_gto_basis_t    basis;
    float*            xyz;          // bohr, one per atom
    size_t            num_atoms;
    size_t            num_ao;
    double*           rows;         // the orbitals the density is a sum of (md_qm_density_orbitals), num_occ x num_ao
    double*           weight;       // [num_occ]
    size_t            num_occ;
    float             lo[3], hi[3]; // the atoms' bounds, bohr
} bench_qm_t;

// The file's total density, or of a file with one spin channel that one's, whose occupations are then the totals.
// False, with an error printed and nothing to free, where the file has no basis, geometry or orbitals.
bool bench_qm_load(bench_t* b, bench_qm_t* q, const bench_file_t* f);
void bench_qm_free(bench_qm_t* q);

// Coefficients of up to num alpha orbitals in the file's order, the first 'below' under the highest occupied: rows of
// num_ao in the arena, and how many. 0 where the file has none.
size_t bench_qm_orbitals(double** out_rows, bench_qm_t* q, size_t below, size_t num);

// A grid over the atoms and margin beyond them, h apart (bohr)
struct md_grid_t bench_qm_grid(const bench_qm_t* q, double h, double margin);
