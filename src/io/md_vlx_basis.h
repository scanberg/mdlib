#pragma once

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#include <core/md_str.h>
#include <md_types.h>
#include <md_gto.h>

// The basis sets of VeloxChem: a text file for each, with the functions of every element it covers.
//
//   @BASIS_SET 6-31G_D,P_
//   @ATOMBASIS C
//   S 6   1                                 A function: its angular momentum (S P D F G H I) and number of primitives. The 1 may
//                                           be left out
//   3.047524880000e+03  1.834737132000e-03  The exponent of each (bohr^-2), and its coefficient
//   ...
//   @END
//
// What is read of one is the basis of a molecule, in the terms of md_gto.h. It does not take HDF5, as the results of VeloxChem do
// (md_vlx.h).

struct md_allocator_i;

#ifdef __cplusplus
extern "C" {
#endif

// The basis of num_atoms atoms by their elements, in the basis set of a file or of its text. A shell for each function of each atom:
// by angular momentum, then by atom, then in the order of the file, with normalized coefficients.
// False (logged) if it is no basis set, or has no functions for one of the atoms, or has some of an angular momentum past
// MD_GTO_MAX_ANGULAR_MOMENTUM. Release with md_gto_basis_free.
bool md_vlx_basis_init_from_str (md_gto_basis_t* basis, md_str_t str,  const md_atomic_number_t* atomic_number, size_t num_atoms, struct md_allocator_i* alloc);
bool md_vlx_basis_init_from_file(md_gto_basis_t* basis, md_str_t path, const md_atomic_number_t* atomic_number, size_t num_atoms, struct md_allocator_i* alloc);

// Which row VeloxChem has each spherical AO of such a basis in (C, D, S and all else it has by AO): there they go by angular
// momentum, then by which of the 2l + 1 of a shell they are, then by atom and function. Here the 2l + 1 of a shell are next to each
// other. What the ao_perm of md_gto_sph_to_cart_orbitals takes.
// out_row: [md_gto_basis_num_sph_ao(basis)]
void md_vlx_basis_ao_rows(int* out_row, const md_gto_basis_t* basis);

#ifdef __cplusplus
}
#endif
