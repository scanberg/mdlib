#include <md_vlx.h>

#include <core/md_file.h>
#include <core/md_path.h>
#include <core/md_format.h>
#include <core/md_log.h>
#include <core/md_parse.h>
#include <core/md_reader.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_writer.h>
#include <core/md_hash.h>
#include <core/md_linalg.h>
#include <core/md_vec_math.h>

#include <md_types.h>
#include <md_io.h>
#include <md_system.h>
#include <md_gto.h>
#include <md_qm.h>
#include <md_infer.h>
#include <md_pot.h>

#include <hdf5.h>
#include "md_hdf5.h"
#include <md_element.h>
#include <core/md_executor.h>


// ---------------------------------------------------------------------------
// Reader-internal types.
//
// These used to live in md_vlx.h. Nothing outside this file may name them: what a VeloxChem file
// carries reaches a consumer as system attributes (see the table in md_vlx.h), not as a struct or
// an enum declared here. Keeping them file local is what makes that true rather than aspirational.
// ---------------------------------------------------------------------------

// XPS: one entry per computed core-hole state.
// VeloxChem performs the calculation per element, removing one core electron from each atom of that
// element in turn and taking the total energy difference against the ground state (delta-SCF).
// Field order is deliberate: 'ionization_energy' and 'contribution' are both double and adjacent so
// a plotting consumer can take them as x/y with stride = sizeof(vlx_xps_entry_t) - which is exactly
// what vlx_publish_column does when it publishes them as two contiguous attributes.
typedef struct vlx_xps_entry_t {
	double       ionization_energy;	// unit: eV
	double       contribution;		// Fraction of the core MO localized on 'atom_index'
	int32_t      atom_index;		// Index into the molecular structure
	int32_t      mo_index;			// Index into the MO (orbital) arrays
	md_atomic_number_t element;			// Atomic number, matches the owning group
	bool         is_delocalized;	// Core hole is spread over several symmetry equivalent atoms
} vlx_xps_entry_t;


typedef enum {
	VLX_SPIN_ALPHA = 0,
	VLX_SPIN_BETA  = 1,
} vlx_spin_t;

typedef enum {
	VLX_TRANSITION_ATTACHMENT = 0,
	VLX_TRANSITION_DETACHMENT = 1,
	VLX_TRANSITION_DIFFERENCE = 2,
} vlx_transition_type_t;

typedef enum {
	VLX_SCF_UNKNOWN = 0,
	VLX_SCF_RESTRICTED,
	VLX_SCF_RESTRICTED_OPENSHELL,
	VLX_SCF_UNRESTRICTED,
} vlx_scf_type_t;

typedef enum {
	VLX_RSP_UNKNOWN = 0,
	VLX_RSP_LINEAR,			// Linear response (frequency-dependent polarizabilities)
	VLX_RSP_CPP,				// Complex Polarization Propagator
	VLX_RSP_C6,				// Homomolecular C_6 value (in a.u.)
	VLX_RSP_TPA,		        // Two-photon Absorption (TPA) cross-sections
	VLX_RSP_TPA_TRANSITION,  // Two-Photon Absorption transition properties
	VLX_RSP_RIXS,			// Resonant Inelastic X-ray Scattering (RIXS) cross-sections
} vlx_rsp_type_t;

// PES (Potential Energy Surface) operations (Geometry Optimizations)
typedef enum {
	VLX_OPT_UNKNOWN = 0,
	VLX_OPT_GEOMETRY,			// Local minimum optimization (Ground state or excited state)
	VLX_OPT_CONSTRAINED,			// Optimization with geometric constraints
	VLX_OPT_TS,					// First-order saddle point optimization (Transition State)
	VLX_OPT_IRC,					// Reaction path optimization (Intrinsic Reaction Coordinate)
	VLX_OPT_COUNT,
} vlx_opt_type_t;

// A practical upper bound on the natural transition orbital pairs one excited state can carry.
// Generous for any real calculation and small enough that a row sits on the stack; the extract
// truncates at whatever capacity it is given, so this is a convenience and not a limit of the data.
#define VLX_NTO_MAX_LAMBDAS 32



// How the values of a dataset are laid down in the file, when they are one contiguous run of IEEE
// floats that can be read with a plain file read. NONE: any other way - chunked, compressed, compact
// or of another type - and read through HDF5.
typedef enum vlx_raw_t {
	VLX_RAW_NONE = 0,
	VLX_RAW_F32LE,
	VLX_RAW_F32BE,
	VLX_RAW_F64LE,
	VLX_RAW_F64BE,
} vlx_raw_t;

#include <float.h>
#include <math.h>
#include <stdlib.h>	// qsort

#define ANGSTROM_TO_BOHR 1.8897261246257702
#define BOHR_TO_ANGSTROM 0.5291772109029999

// A natural transition orbital pair whose weight is below this is not one
#define VLX_NTO_EIGENVALUE_EPSILON 1.0e-14


/*

COMMENTS (Robin):

This file is meant to cover the VeloxChem file format.
Alot of the functionality for constructing and extracting basis functions and gaussian type orbitals is extracted from the VeloxChem source code.
https://github.com/VeloxChem/VeloxChem which is released under the LGPL-3.0 license.

*/

// Single contracted basis function
typedef struct basis_set_func_t {
	uint8_t  type; // Azimuthal Quantum Number
	uint8_t  param_count;
	uint16_t param_offset;
} basis_set_func_t;

typedef struct basis_set_basis_t {
	uint8_t  max_type;
	uint8_t  basis_func_count;
	uint16_t basis_func_offset;
} basis_set_basis_t;

typedef struct basis_set_t {
	md_str_t identifier;
	struct {
		size_t count;
		double* exponents;
		double* normalization_coefficients;
	} param;

	struct {
		size_t count;
		basis_set_func_t* data;
	} basis_func;

	// The atom basis entries are implicitly stored in the order of atomic numbers
	// 0 is a NULL entry, 1 = Hydrogen, 2 = Helium etc.
	struct {
		size_t count;
		basis_set_basis_t* data;
	} atom_basis;
} basis_set_t;

// New format

typedef struct vlx_1d_data_t {
	size_t  size;
	double* data;
} vlx_1d_data_t;

typedef struct vlx_2d_data_t {
	size_t  size[2];
	double* data;
} vlx_2d_data_t;

typedef struct vlx_orbital_t {
	vlx_2d_data_t coefficients;
	vlx_1d_data_t energy;
	vlx_1d_data_t occupancy;
} vlx_orbital_t;


// Self Consistent Field
typedef struct vlx_scf_t {
	vlx_scf_type_t type;

	double energy;
	md_double3_t ground_state_dipole_moment;

	vlx_orbital_t alpha;
	vlx_orbital_t beta;

	// D_alpha, D_beta and S are not read: a density is made from the orbitals (md_qm_density_factors), the
	// overlap a consumer reads is integrated from the basis (md_qm_publish_overlap). S's dimensions, where
	// the file has one, are checked against the basis set.

	// Whether the file carried ground_state_dipole_moment. Not every version writes it, and a zero
	// dipole is a value: publishing one for a file that never said so would be a claim about the molecule.
	bool has_ground_state_dipole_moment;
} vlx_scf_t;


typedef struct vlx_rsp_t {
	vlx_rsp_type_t type;

	size_t   number_of_frequencies;
	size_t   num_core;
	size_t   num_valence;
	size_t   num_virtual;

	md_double3_t* electric_transition_dipoles;
	md_double3_t* magnetic_transition_dipoles;
	md_double3_t* velocity_transition_dipoles;


	// Linear only: the response eigenvectors, [states][num_occ * num_vir (* 2 with Y)]. Only their SHAPE is
	// read at load (solution_matrix.data stays NULL): the values are read from the file state by state on
	// demand (vlx/rsp/solution_matrix, vlx_rsp_source_t). Where they are: one dataset per state (rsp/S1,
	// rsp/S2, ...) or the rows of one matrix (rsp/full_solutions_matrix); solution_offset[state] is the
	// first byte of each state's values when every state is one run of IEEE floats in solution_raw's
	// encoding, else -1 throughout and they are read through HDF5.
	vlx_2d_data_t solution_matrix;
	bool          solution_per_state;
	int64_t*      solution_offset;
	vlx_raw_t     solution_raw;
} vlx_rsp_t;

// The classical environment of a polarizable embedding run: the sites of the potential file the SCF
// settings name (scf/potfile), resolved once at load. Empty (count 0) when the run had no potential,
// the file was not found beside the .h5, or this load supplements a system somebody else built.
//
// The charges and polarizabilities are PER SITE, already expanded from the file's per fragment TYPE
// rows by the rule VeloxChem itself applies (see vlx_mm_resolve_parameters). A file that rule does not
// fit is not the potential the run used, and is then not used at all - count stays 0.
//
// The sites become atoms in the order of their FRAGMENT NUMBERS (see vlx_mm_order_sites), not the
// order the file lists them in: 'order' is the bridge, and the per site arrays stay in file order.
typedef struct vlx_mm_t {
	md_pot_t  pot;
	size_t    count;			// Sites, == pot.num_sites
	double*   charge;			// [count] e, by file row
	double*   polarizability;	// [count] isotropic, bohr^3 - one third of the trace of the site's tensor, by file row
	bool*     polarizable;		// [count] a site the embedding induces a dipole on (vlx_mm_site_polarizable), by file row
	size_t    num_polarizable;	// Sites for which 'polarizable' holds
	uint32_t* order;			// [count] the file row of the k-th site as an atom of the system
	bool      in_system;		// The sites were appended to the system's atoms, after the QM atoms
	uint32_t* sample;			// [count] the sample of the environment each site is of, by file row (vlx_read_mm_samples); NULL for one
	size_t    num_samples;
} vlx_mm_t;



typedef struct vlx_t {
	basis_set_t basis_set;

	md_str_t  basis_set_ident;
	md_str_t  dft_func_label;
	md_str_t  potfile_text;

	// The file as it was read, for what is read from it later on demand (the density properties):
	// where it is, its size and last write time then, and vlx_h5_identity of what it held.
	md_str_t          filename;
	md_file_info_t file_info;
	uint64_t       identity;


	size_t number_of_atoms;
	size_t number_of_alpha_electrons;
	size_t number_of_beta_electrons;

	double molecular_charge;
	double nuclear_repulsion_energy;
	size_t spin_multiplicity;

	// Arrays (length = number_of_atoms)
	md_double3_t* atom_coordinates;


	// Data blocks
	vlx_scf_t scf;
	vlx_rsp_t rsp;
	vlx_mm_t  mm;

	md_atomic_number_t* atomic_numbers;
	int* local_to_global_atom_idx; // Maps local atom indices to global system indices for subsystems. NULL if not a subsystem.
	// ao_remap[shell_ao_idx] = vlx_ao_idx
	// Maps from shell order (angl→atom→func→isph) to VeloxChem matrix row order (angl→isph→atom→func).
	// Built by vlx_resolve_basis_set() straight after the core block; used to read every AO matrix the
	// file carries - C, D and the density properties - in shell order.
	int* ao_remap;
	const struct md_executor_t* executor;	// what the loader's heavy loops run on (md_executor.h); NULL: the calling thread

	// The number of atomic orbitals the basis set spans over this molecule, in VeloxChem's spherical
	// (pure) basis: the dimension every AO matrix has AS STORED IN THE FILE, and the length of ao_remap.
	// Derived from the basis set and the nuclear charges alone, both of which the root of the file
	// names, so it is known before any block is read and whether or not there is an SCF block at all.
	// AO-indexed data is checked against this, never the other way round. 0 when no basis is named.
	//
	// Not the dimension of the orbitals as they are held and published (Cartesian); that is md_gto_basis_num_ao().
	size_t num_sph_ao;


	// The system every block is read INTO. A reader's destination is the attribute table, not this
	// struct: what stays here is only what a later step still has to look at - the atom list the
	// basis is built over, and the orbitals (which point at the table's own copy, see
	// vlx_read_orbitals). Everything else goes straight into 'sys' as it is read.
	struct md_system_t* sys;

	struct md_allocator_i* arena;
} vlx_t;

// ---------------------------------------------------------------------------
// ATTRIBUTE PUBLISHING
//
// Everything a file carries reaches a consumer as an attribute on the system, so these sit ahead of
// the readers rather than after them: a reader's destination IS the table, and the shortest path
// from an HDF5 dataset to it is vlx_publish_h5_* below, which reads into the storage the table just
// reserved. Nothing here names vlx_t - the table is the output, not the reader.
// ---------------------------------------------------------------------------


// Units the QM blocks are stated in. Not in md_unit.h because nothing outside quantum chemistry asks
// for them, and a unit only ever constructed in one place is better constructed there than named
// globally - but they are needed by the readers now that a reader publishes what it reads, so they
// sit here rather than inside one function.

// The two calculation-kind enums as TEXT, for the attribute table.
//
// Text and not the enum's integer: a number in the table is a contract on THIS header's ordering,
// which nothing else can read and which an inserted enumerator silently breaks. A second QM reader
// naming its own run "rixs" says the same thing without ever having heard of vlx_rsp_type_t,
// which is the whole reason these leave the reader at all. The strings are the enumerator names
// lowercased, so nothing is needed to read the mapping by.
//
// UNKNOWN publishes nothing rather than the word "unknown": an absent path already means "this file
// does not say", and a consumer which has to handle the absent case gains nothing from a second
// spelling of it.
static md_str_t vlx_rsp_type_str(vlx_rsp_type_t type) {
	switch (type) {
	case VLX_RSP_LINEAR:			return MD_STR_LIT("linear");
	case VLX_RSP_CPP:			return MD_STR_LIT("cpp");
	case VLX_RSP_C6:				return MD_STR_LIT("c6");
	case VLX_RSP_TPA:			return MD_STR_LIT("tpa");
	case VLX_RSP_TPA_TRANSITION:	return MD_STR_LIT("tpa_transition");
	case VLX_RSP_RIXS:			return MD_STR_LIT("rixs");
	case VLX_RSP_UNKNOWN:
	default:						return (md_str_t){0};
	}
}

static md_str_t vlx_scf_type_str(vlx_scf_type_t type) {
	switch (type) {
	case VLX_SCF_RESTRICTED:				return MD_STR_LIT("restricted");
	case VLX_SCF_RESTRICTED_OPENSHELL:	return MD_STR_LIT("restricted_openshell");
	case VLX_SCF_UNRESTRICTED:			return MD_STR_LIT("unrestricted");
	case VLX_SCF_UNKNOWN:
	default:								return (md_str_t){0};
	}
}

static md_str_t vlx_opt_type_str(vlx_opt_type_t type) {
	switch (type) {
	case VLX_OPT_GEOMETRY:		return MD_STR_LIT("geometry");
	case VLX_OPT_CONSTRAINED:	return MD_STR_LIT("constrained");
	case VLX_OPT_TS:				return MD_STR_LIT("transition_state");
	case VLX_OPT_IRC:			return MD_STR_LIT("irc");
	case VLX_OPT_UNKNOWN:
	case VLX_OPT_COUNT:
	default:						return (md_str_t){0};
	}
}

// Forward declarations for the reader-internal accessors below. All static: the vlx object is a
// parse-time scratch representation and nothing outside this file names it.
static vlx_t* vlx_create(struct md_allocator_i* backing, struct md_system_t* sys);
static void   vlx_destroy(vlx_t* vlx);
static size_t vlx_number_of_atoms(const vlx_t* vlx);
static size_t vlx_number_of_electrons(const vlx_t* vlx, vlx_spin_t spin);
static const md_double3_t* vlx_atom_coordinates(const vlx_t* vlx);
static const uint8_t* vlx_atomic_numbers(const vlx_t* vlx);
static const int* vlx_local_to_global_atom_idx(const vlx_t* vlx);
static md_double3_t vlx_scf_ground_state_dipole_moment(const vlx_t* vlx);

static size_t vlx_scf_number_of_molecular_orbitals(const vlx_t* vlx);
static const double* vlx_scf_mo_occupancy(const vlx_t* vlx, vlx_spin_t spin);
static const double* vlx_scf_mo_energy(const vlx_t* vlx, vlx_spin_t spin);
static bool vlx_gto_basis_extract(md_gto_basis_t* out, const vlx_t* vlx, struct md_allocator_i* alloc);
static size_t vlx_rsp_number_of_excited_states(const vlx_t* vlx);
static const md_double3_t* vlx_rsp_electric_transition_dipole_moments(const vlx_t* vlx);
static const md_double3_t* vlx_rsp_magnetic_transition_dipole_moments(const vlx_t* vlx);
static const md_double3_t* vlx_rsp_velocity_transition_dipole_moments(const vlx_t* vlx);
static bool vlx_rsp_has_nto(const vlx_t* vlx);
static bool vlx_system_begin(vlx_t* vlx, md_system_state_t* state);
// Publishes what could NOT be published as it was read.
//
// Every block that is a straight pass-through - the SCF history, the response series, the
// vibrational and optimisation blocks, XPS, the per atom properties - is published by its own
// reader, straight into the storage the attribute table reserved. What is left here is everything
// whose shape or content is not known until the whole file is in hand: the AO data, which has to be
// permuted into shell order and converted out of the spherical basis before it means anything; the
// densities and transition densities computed from it; the NTOs; and the dipole groups, whose origin
// is a property of the molecule rather than of any one block.
static void vlx_publish_whole_file_attributes(struct md_system_t* sys, const vlx_t* vlx);

static int char_to_angular_momentum_type(int c) {
	switch (c) {
	case 'S': return 0;
	case 'P': return 1;
	case 'D': return 2;
	case 'F': return 3;
	case 'G': return 4;
	// Parsed so that a basis file which has them for some elements can be read at all (VeloxChem's CC-PVQZ has h
	// functions for the transition metals); a molecule that would use one is refused in vlx_resolve_basis_set.
	case 'H': return 5;
	case 'I': return 6;
	default: return -1;
	}
}

static inline basis_set_basis_t* basis_set_get_atom_basis(const basis_set_t* basis_set, int atomic_number) {
	if (atomic_number < (int)basis_set->atom_basis.count) {
		return basis_set->atom_basis.data + atomic_number;
	}
	return NULL;
}

static inline int compute_max_angular_momentum(const basis_set_t* basis_set, const md_atomic_number_t* atomic_numbers, size_t count) {
	MD_ASSERT(basis_set);
	MD_ASSERT(atomic_numbers);
	int max_angl = 0;
	for (size_t i = 0; i < count; ++i) {
		const basis_set_basis_t* atom_basis = basis_set_get_atom_basis(basis_set, atomic_numbers[i]);
		max_angl = MD_MAX(max_angl, (int)atom_basis->max_type);
	}
	return max_angl;
}

typedef struct basis_func_t {
    int type;
    int count;
    double* exponents;
    double* normalization_coefficients;
} basis_func_t;

static inline basis_func_t get_basis_func(const basis_set_t* basis_set, int basis_func_idx) {
	basis_set_func_t func = basis_set->basis_func.data[basis_func_idx];
	return (basis_func_t) {
		.type = func.type,
		.count = func.param_count,
		.exponents = basis_set->param.exponents + func.param_offset,
		.normalization_coefficients = basis_set->param.normalization_coefficients + func.param_offset,
	};
}

static size_t basis_set_extract_atomic_basis_func_angl(basis_func_t* out_funcs, size_t cap_funcs, const basis_set_t* basis_set, int atomic_number, int angl) {
    size_t count = 0;

    basis_set_basis_t* atom_basis = basis_set_get_atom_basis(basis_set, atomic_number);
    if (atom_basis) {
        int beg = atom_basis->basis_func_offset;
        int end = atom_basis->basis_func_offset + atom_basis->basis_func_count;
        for (int i = beg; i < end; ++i) {
            if (count == cap_funcs) break;
            if (basis_set->basis_func.data[i].type == angl) {
                out_funcs[count++] = get_basis_func(basis_set, i);
            }
        }
    }

    return count;
}

static size_t basis_set_count_atomic_basis_func(const basis_set_t* basis_set, int atomic_number, int angl) {
    size_t count = 0;
    basis_set_basis_t* atom_basis = basis_set_get_atom_basis(basis_set, atomic_number);
    if (atom_basis) {
        int beg = atom_basis->basis_func_offset;
        int end = atom_basis->basis_func_offset + atom_basis->basis_func_count;
        for (int i = beg; i < end; ++i) {
            if (basis_set->basis_func.data[i].type == angl) {
                count++;
            }
        }
    }
    return count;
}

// The number of atomic orbitals the basis set spans over the molecule, in VeloxChem's spherical basis
// or in the Cartesian one md_gto_basis_t uses.
// A pure function of the basis set and the nuclear charges - nothing any computed block holds - which
// is what lets the AO dimension be known before, and without, an SCF block.
//
// Returns 0 when an atom's element is not in the basis set. A basis that does not cover the molecule
// has no AO count: a partial sum would be a wrong number that every dimension check downstream then
// agrees with, where 0 stops the load at the point the cause is still visible.
static size_t vlx_basis_num_ao(const vlx_t* vlx, bool cartesian) {
	MD_ASSERT(vlx);
	if (!vlx->basis_set.atom_basis.count || !vlx->atomic_numbers) {
		return 0;
	}


	size_t count = 0;
	for (size_t i = 0; i < vlx->number_of_atoms; ++i) {
		const int z = (int)vlx->atomic_numbers[i];
		const basis_set_basis_t* atom_basis = basis_set_get_atom_basis(&vlx->basis_set, z);
		if (!atom_basis || atom_basis->basis_func_count == 0) {
			MD_LOG_ERROR("Basis set '" MD_STR_FMT "' has no functions for atom %zu (Z = %i)", MD_STR_ARG(vlx->basis_set_ident), i, z);
			return 0;
		}
		for (size_t j = 0; j < atom_basis->basis_func_count; ++j) {
			const basis_set_func_t* func = &vlx->basis_set.basis_func.data[atom_basis->basis_func_offset + j];
			count += cartesian ? md_gto_num_cart_ao(func->type) : md_gto_num_sph_ao(func->type);
		}
	}
	return count;
}

static size_t vlx_basis_num_sph_ao(const vlx_t* vlx) {
	return vlx_basis_num_ao(vlx, false);
}

// The Cartesian count: the AO dimension of the orbitals as they are held and published (vlx_read_orbitals).
static size_t vlx_basis_num_cart_ao(const vlx_t* vlx) {
	return vlx_basis_num_ao(vlx, true);
}

// Build a permutation table that maps from shell order (angl→atom→func→isph)
// to VeloxChem matrix row order (angl→isph→atom→func).
// ao_remap[shell_ao_idx] = vlx_ao_idx.
// Returns the total number of AOs (length of the table), or 0 on failure.
static bool build_ao_remap(int* out_remap, size_t capacity, const vlx_t* vlx) {
	MD_ASSERT(out_remap);
	MD_ASSERT(vlx);

	int natoms   = (int)vlx->number_of_atoms;
	int max_angl = compute_max_angular_momentum(&vlx->basis_set, vlx->atomic_numbers, vlx->number_of_atoms);

	// First, count total AOs
	size_t num_aos = 0;
	for (int angl = 0; angl <= max_angl; angl++) {
		int nsph = (int)md_gto_num_sph_ao((uint32_t)angl);
		for (int atomidx = 0; atomidx < natoms; atomidx++) {
			int idelem = vlx->atomic_numbers[atomidx];
			size_t num_funcs = basis_set_count_atomic_basis_func(&vlx->basis_set, idelem, angl);
			num_aos += (size_t)nsph * num_funcs;
		}
	}

	if (num_aos != capacity) {
		MD_LOG_ERROR("Capacity of remap table did not match the number of AOs found in the basis set");
		return false;
	}

	md_memset(out_remap, 0, sizeof(int) * num_aos);

	// VeloxChem matrix AO index: angl → isph → atom → func
	// Shell AO index:            angl → atom → func → isph
	//
	// We walk shell order (outer loop) and record where each entry maps in VLX order.
	// vlx_ao_start[angl][isph][atom] is needed. We pre-compute the vlx base offset per
	// (angl, isph, atom) by walking the vlx ordering once.

	// Compute vlx_base[angl][isph][atomidx] = starting VLX AO index for that group.
	// Flat: vlx_base[angl * (max_angl+1) * natoms + isph * natoms + atomidx]
	// But isph is up to 2*max_angl+1. Use a temp VLA-style allocation.
	int max_nsph = 2 * max_angl + 1;
	md_temp_scope_t temp = md_temp_begin();
	int* vlx_base = (int*)md_temp_alloc(temp, sizeof(int) * (max_angl + 1) * max_nsph * natoms);
	int* vlx_num  = (int*)md_temp_alloc(temp, sizeof(int) * (max_angl + 1) * natoms);
	md_memset(vlx_base, 0, sizeof(int) * (max_angl + 1) * max_nsph * natoms);
	md_memset(vlx_num,  0, sizeof(int) * (max_angl + 1) * natoms);

	// Count funcs per (angl, atom) so we know stride for vlx_base
	for (int angl = 0; angl <= max_angl; angl++) {
		for (int atomidx = 0; atomidx < natoms; atomidx++) {
			int idelem = vlx->atomic_numbers[atomidx];
			basis_func_t bf[128];
			size_t nf = basis_set_extract_atomic_basis_func_angl(bf, MD_COUNTOF(bf), &vlx->basis_set, idelem, angl);
			vlx_num[angl * natoms + atomidx] = (int)nf;
		}
	}

	// Walk VLX order to fill vlx_base
	int vlx_idx = 0;
	for (int angl = 0; angl <= max_angl; angl++) {
		int nsph = (int)md_gto_num_sph_ao((uint32_t)angl);
		for (int isph = 0; isph < nsph; isph++) {
			for (int atomidx = 0; atomidx < natoms; atomidx++) {
				vlx_base[angl * max_nsph * natoms + isph * natoms + atomidx] = vlx_idx;
				vlx_idx += vlx_num[angl * natoms + atomidx];
			}
		}
	}

	// Now walk shell order and fill remap
	int shell_idx = 0;
	for (int angl = 0; angl <= max_angl; angl++) {
		int nsph = (int)md_gto_num_sph_ao((uint32_t)angl);
		for (int atomidx = 0; atomidx < natoms; atomidx++) {
			int nfuncs = vlx_num[angl * natoms + atomidx];
			for (int funcidx = 0; funcidx < nfuncs; funcidx++) {
				for (int isph = 0; isph < nsph; isph++, shell_idx++) {
					int base = vlx_base[angl * max_nsph * natoms + isph * natoms + atomidx];
					out_remap[shell_idx] = base + funcidx;
				}
			}
		}
	}

	md_temp_end(temp);
	return true;
}

static inline double compute_overlap(basis_func_t func, int i, int j) {
	const double fab  = 1.0 / (func.exponents[i] + func.exponents[j]);
	const double fab2 = fab * fab;
	const double ovl = func.normalization_coefficients[i] * func.normalization_coefficients[j] * pow(MD_PI * fab, 1.5);

	switch (func.type) {
	case 0: return ovl;
	case 1: return 0.5 * fab * ovl;
	case 2: return 3.0 * fab2 * ovl;
	case 3: return 7.5 * fab2 * fab * ovl;
	case 4: return 420.0 * fab2 * fab2 * ovl;
	case 5: return 1890.0 * fab2 * fab2 * fab * ovl;
	case 6: return 41580.0 * fab2 * fab2 * fab2 * ovl;
	default:
		MD_ASSERT(false);
		return 0;
	}
}

static void rescale_basis_func(basis_func_t func) {
	const double fpi = 2.0 / MD_PI;

	for (int i = 0; i < func.count; i++) {
		func.normalization_coefficients[i] *= pow(func.exponents[i] * fpi, 0.75);
	}

	if (func.type < 0 || 6 < func.type) {
		MD_LOG_DEBUG("Invalid basis function type supplied in rescaling");
		return;
	}

	static const double f_table[] = {
		0,
		2.0,
		1.15470053837925152902, // 2.0 / sqrt(3.0)
		1.03279555898864450271, // 4.0 / sqrt(15.0)
		0.19518001458970663587, // 2.0 / sqrt(105.0)
		0.13012000972647109058, // 4.0 / sqrt(945.0)
		0.03923265908909997910, // 4.0 / sqrt(10395.0)
	};

	double f = f_table[func.type];
	double e = (double)func.type * 0.5;

	for (int i = 0; i < func.count; i++) {
		func.normalization_coefficients[i] *= pow(f * func.exponents[i], e);
	}
}

static void normalize_basis_set(basis_set_t* basis_set) {
	for (size_t func_idx = 0; func_idx < basis_set->basis_func.count; ++func_idx) {
		basis_func_t func = get_basis_func(basis_set, (int)func_idx);
		// uncontracted basis, set expansion coeficient to 1.0
		if (func.count == 1) func.normalization_coefficients[0] = 1.0;

		// normalize primitive GBFs
		rescale_basis_func(func);

		// compute overlap
		double ovl = 0.0;
		for (int i = 0; i < func.count; i++) {
			ovl += compute_overlap(func, i, i);
			for (int j = i + 1; j < func.count; j++) {
				ovl += 2.0 * compute_overlap(func, i, j);
			}
		}

		// renormalize primitive BFs
		ovl = 1.0 / sqrt(ovl);
		for (int i = 0; i < func.count; i++) {
			func.normalization_coefficients[i] *= ovl;
		}
	}
}

static bool parse_basis_set(basis_set_t* basis_set, md_reader_i* reader, md_allocator_i* alloc) {
	md_memset(basis_set, 0, sizeof(basis_set_t));

	md_str_t line;
	md_str_t tok[4];
	size_t line_count = 0;

	// Insert null_basis element for index 0
	const basis_set_basis_t null_basis = {0};

	basis_set_basis_t* curr_atom_basis = NULL;
	while (md_reader_extract_line(reader, &line)) {
		line_count += 1;
		md_str_t line_original = line;
		size_t num_tok = md_parse_next_tokens(tok, MD_COUNTOF(tok), &line);
		if (!num_tok) continue;

		if ((num_tok == 2 || num_tok == 3) && md_str_eq(tok[0], MD_STR_LIT("@BASIS_SET"))) {
			// In the case of renamed identifiers using the alias table, there is an additional token which provides the original identifier (prepended with an !)
			md_str_t ident = {0};
			if (num_tok == 2)
				ident = tok[1];
			else {
				ident = md_str_substr(tok[2], 1, SIZE_MAX);
			}
			MD_LOG_DEBUG("Parsing Basis Set with identifier: '" MD_STR_FMT "'", MD_STR_ARG(ident));
			basis_set->identifier = md_alloc_str(alloc, ident);
		}
		else if (num_tok == 2 && md_str_eq(tok[0], MD_STR_LIT("@ATOMBASIS"))) {
			int atomic_number = md_atomic_number_from_symbol(tok[1], true);
			if (atomic_number == 0) {
				MD_LOG_ERROR("Unrecognized element '" MD_STR_FMT "' in basis set", MD_STR_ARG(tok[1]));
				return false;
			}
			basis_set_basis_t atom_basis = {
				.max_type = 0,
				.basis_func_count = 0,
				.basis_func_offset = (uint16_t)basis_set->basis_func.count,
			};

			// Grow the array and fill in slots with null_basis
			while ((int)md_array_size(basis_set->atom_basis.data) < atomic_number) {
				md_array_push(basis_set->atom_basis.data, null_basis, alloc);
			}

			md_array_push(basis_set->atom_basis.data, atom_basis, alloc);
			curr_atom_basis = md_array_last(basis_set->atom_basis.data);

			basis_set->atom_basis.count = md_array_size(basis_set->atom_basis.data);
		}
		else if (num_tok == 1 && md_str_eq(tok[0], MD_STR_LIT("@END"))) {
			curr_atom_basis = NULL;
		}
		else if (num_tok == 3) {
			int type = char_to_angular_momentum_type(tok[0].ptr[0]);
			if (type == -1) {
				MD_LOG_ERROR("Unrecognized angular momentum type '" MD_STR_FMT "' in basis set", MD_STR_ARG(tok[0]));
				MD_LOG_ERROR("This occured on line %zu: '" MD_STR_FMT "'", line_count, MD_STR_ARG(line_original));

				return false;
			}
			int count = (int)md_parse_int(tok[1]);
			if (count == 0 || count > 255) {
				MD_LOG_ERROR("Invalid number of coefficients in atom basis in basis set");
				return false;
			}

			if (curr_atom_basis == NULL) {
				MD_LOG_ERROR("No atom basis has been defined for supplied coefficients");
				return false;
			}

			// We have a new basis function for the current atom basis
			basis_set_func_t basis_func = {
				.type = (uint8_t)type,
				.param_count = (uint8_t)count,
				.param_offset = (uint16_t)basis_set->param.count,
			};
			md_array_push(basis_set->basis_func.data, basis_func, alloc);
			basis_set->basis_func.count += 1;

			for (int i = 0; i < count; ++i) {
				if (!md_reader_extract_line(reader, &line)) {
					MD_LOG_ERROR("Failed to parse coefficients in atom basis function");
					return false;
				}
				num_tok = md_parse_next_tokens(tok, MD_COUNTOF(tok), &line);
				if (num_tok != 2) {
					MD_LOG_ERROR("Unexpected number of parameters in atom basis function coefficients");
					return false;
				}
				char buf[64];
				md_str_copy_to_char_buf(buf, sizeof(buf), tok[0]);

				double exponent = md_parse_float(tok[0]);
				double coeff    = md_parse_float(tok[1]);
				
				md_array_push(basis_set->param.exponents, exponent, alloc);
				md_array_push(basis_set->param.normalization_coefficients, coeff, alloc);
				basis_set->param.count += 1;
			}

			curr_atom_basis->basis_func_count += 1;
			curr_atom_basis->max_type = MD_MAX(curr_atom_basis->max_type, (uint8_t)type);
		}
	}

	return true;
}

// Every HDF5 call this reader makes is made inside one of these scopes: the shared mdlib HDF5 lock
// (md_hdf5.h), which serialises it against the other HDF5 readers and the providers they leave behind,
// and which also silences HDF5's own error printing - this reader probes for optional data constantly
// and reports its own failures through MD_LOG_* with the offending field name, so the automatic
// handler is pure noise. Taken at the outermost function that touches HDF5; it is not recursive.
typedef md_hdf5_lock_t h5_error_scope_t;

static h5_error_scope_t h5_error_scope_begin(void) {
	return md_hdf5_lock();
}

static void h5_error_scope_end(h5_error_scope_t scope) {
	md_hdf5_unlock(scope);
}

// H5Lexists() only tolerates a missing *final* path component. If an intermediate
// group is absent it fails outright and, with the default error handler installed,
// dumps a full diagnostic stack to stderr. Nearly every probe in this file is for
// optional data (a file without TPA has no "tpa_strengths" group at all), so walk
// the path one component at a time and stop at the first miss.
//
// Returns false both for "not present" and for a genuine error; callers here only
// care whether the data is usable.
static bool h5_link_exists(hid_t loc_id, const char* path) {
	if (!path || !*path) return false;

	const size_t len = strlen(path);

	char buf[512];
	if (len >= sizeof(buf)) {
		MD_LOG_ERROR("HDF5 path exceeds %zu characters: '%s'", sizeof(buf) - 1, path);
		return false;
	}
	md_memcpy(buf, path, len + 1);

	for (size_t i = 0; i < len; ++i) {
		if (buf[i] != '/') continue;
		if (i == 0 || buf[i - 1] == '/') continue;  // leading or repeated separator

		buf[i] = '\0';
		const htri_t exists = H5Lexists(loc_id, buf, H5P_DEFAULT);
		buf[i] = '/';

		if (exists <= 0) return false;
	}

	return H5Lexists(loc_id, buf, H5P_DEFAULT) > 0;
}

static H5I_type_t h5_get_object_type(hid_t loc_id, const char* name) {
    if (!h5_link_exists(loc_id, name)) {
        return H5I_UNINIT;
    }

    hid_t obj_id = H5Oopen(loc_id, name, H5P_DEFAULT);
    if (obj_id < 0) {
        return H5I_BADID;
    }

    H5I_type_t type = H5Iget_type(obj_id);
    H5Oclose(obj_id);
    return type;
}

// Number of elements in a dataset's dataspace. Returns false on failure.
//
// Every read below uses H5S_ALL for both the memory and file selection, which makes
// H5Dread write *the whole dataset* into the caller's buffer. Any read into a fixed
// size destination must therefore check this first, or a file with an unexpected
// shape silently overruns the destination.
static bool h5_dataset_num_elements(hsize_t* out_count, hid_t dataset_id, const char* field_name) {
	hid_t space_id = H5Dget_space(dataset_id);
	if (space_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to query H5 dataspace for dataset: '%s'", field_name);
		return false;
	}

	const hssize_t npoints = H5Sget_simple_extent_npoints(space_id);
	H5Sclose(space_id);

	if (npoints < 0) {
		MD_LOG_ERROR("Failed to query element count for H5 dataset: '%s'", field_name);
		return false;
	}

	*out_count = (hsize_t)npoints;
	return true;
}

// Reads a dataset expected to hold exactly one element. Returns false if it holds
// anything else, rather than overrunning 'buf'.
static bool h5_read_scalar(void* buf, hid_t file_id, hid_t mem_type_id, const char* field_name) {
	if (!h5_link_exists(file_id, field_name)) {
		return false;
	}

	// Open the dataset containing the double value
	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return false;
	}

	bool result = false;

	hsize_t num_elem = 0;
	if (!h5_dataset_num_elements(&num_elem, dataset_id, field_name)) {
		goto done;
	}
	if (num_elem != 1) {
		MD_LOG_ERROR("Expected a scalar H5 dataset for '%s', got %llu elements", field_name, (unsigned long long)num_elem);
		goto done;
	}

	// Read the dataset into the 'value' variable
	herr_t status = H5Dread(dataset_id, mem_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
	if (status < 0) {
		MD_LOG_ERROR("Failed to read data for H5 dataset: '%s'", field_name);
		goto done;
	}

	result = true;
done:
	H5Dclose(dataset_id);

	return result;
}

static bool h5_read_str(md_str_t* str, hid_t file_id, const char* field_name, md_allocator_i* alloc) {
	bool result = false;

	if (!h5_link_exists(file_id, field_name)) {
		return false;
	}

	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return false;
	}

	hid_t datatype_id = H5Dget_type(dataset_id);
	hid_t space_id = H5Dget_space(dataset_id);

	if (datatype_id == H5I_INVALID_HID || space_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to query H5 datatype/space for dataset: '%s'", field_name);
		goto done;
	}

	if (H5Tget_class(datatype_id) != H5T_STRING) {
		MD_LOG_ERROR("H5 dataset is not a string: '%s'", field_name);
		goto done;
	}

	{
		// Both branches below read with H5S_ALL into storage for a single string.
		hsize_t num_elem = 0;
		if (!h5_dataset_num_elements(&num_elem, dataset_id, field_name)) {
			goto done;
		}
		if (num_elem != 1) {
			MD_LOG_ERROR("Expected a single string in H5 dataset '%s', got %llu", field_name, (unsigned long long)num_elem);
			goto done;
		}
	}

	if (H5Tis_variable_str(datatype_id)) {
		char* tmp = NULL;
		herr_t status = H5Dread(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, &tmp);
		if (status < 0) {
			MD_LOG_ERROR("Failed to read variable-length string for H5 dataset: '%s'", field_name);
			goto done;
		}

		size_t len = tmp ? strlen(tmp) : 0;
		*str = md_alloc_str(alloc, (md_str_t){tmp, len});

		if (tmp) {
			H5free_memory(tmp);
		}
	} else {
		bool fixed_result = false;
		const size_t raw_len = H5Tget_size(datatype_id);
		md_temp_scope_t temp_scope = md_temp_begin_avoid(alloc);
		char* tmp = md_temp_alloc(temp_scope, raw_len + 1);
		if (!tmp) {
			MD_LOG_ERROR("Failed to allocate temporary buffer for H5 dataset: '%s'", field_name);
			goto fixed_done;
		}
		md_memset(tmp, 0, raw_len + 1);

		herr_t status = H5Dread(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
		if (status < 0) {
			MD_LOG_ERROR("Failed to read fixed-length string for H5 dataset: '%s'", field_name);
			goto fixed_done;
		}

		size_t len = strnlen(tmp, raw_len);
		*str = md_alloc_str(alloc, (md_str_t){tmp, len});
		fixed_result = true;

	fixed_done:
		md_temp_end(temp_scope);
		if (!fixed_result) goto done;
	}

	result = true;

done:
	if (datatype_id != H5I_INVALID_HID) H5Tclose(datatype_id);
	if (space_id != H5I_INVALID_HID) H5Sclose(space_id);
	H5Dclose(dataset_id);

	return result;
}

static size_t h5_read_cstr(char* out_str, size_t str_cap, hid_t file_id, const char* field_name) {
    MD_ASSERT(out_str);
	MD_ASSERT(str_cap > 0);
	out_str[0] = '\0';

	if (!h5_link_exists(file_id, field_name)) {
		return 0;
	}

	// Open the dataset
	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return 0;
	}

	size_t result = 0;

	// Get the datatype and space
	hid_t datatype_id = H5Dget_type(dataset_id);  // Get datatype
	if (datatype_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to query H5 datatype for dataset: '%s'", field_name);
		goto done;
	}

	if (H5Tget_class(datatype_id) != H5T_STRING) {
		MD_LOG_ERROR("H5 dataset is not a string: '%s'", field_name);
		goto done;
	}

	{
		// Both branches below read with H5S_ALL into storage for a single string.
		hsize_t num_elem = 0;
		if (!h5_dataset_num_elements(&num_elem, dataset_id, field_name)) {
			goto done;
		}
		if (num_elem != 1) {
			MD_LOG_ERROR("Expected a single string in H5 dataset '%s', got %llu", field_name, (unsigned long long)num_elem);
			goto done;
		}
	}

	if (H5Tis_variable_str(datatype_id)) {
		// Variable-length string
		char* tmp = NULL;
		herr_t status = H5Dread(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, &tmp);
		if (status < 0) {
			MD_LOG_ERROR("Failed to read variable-length string for H5 dataset: '%s'", field_name);
			goto done;
		}

		if (tmp) {
			size_t len = strlen(tmp);
			result = MD_MIN(len, str_cap - 1);
			md_memcpy(out_str, tmp, result);
			out_str[result] = '\0';
			H5free_memory(tmp);
		}
	} else {
      // Fixed-length strings may not be null-terminated, so read into a temporary buffer first.
		bool fixed_result = false;
		size_t size = H5Tget_size(datatype_id);
		md_temp_scope_t temp = md_temp_begin();

		char* tmp = md_temp_alloc(temp, size + 1);
		if (!tmp) {
			MD_LOG_ERROR("Failed to allocate temporary buffer for H5 dataset: '%s'", field_name);
			goto fixed_done;
		}
		md_memset(tmp, 0, size + 1);

		herr_t status = H5Dread(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
		if (status < 0) {
			MD_LOG_ERROR("Failed to read fixed-length string for H5 dataset: '%s'", field_name);
			goto fixed_done;
		}

		size_t len = strnlen(tmp, size);
		result = MD_MIN(len, str_cap - 1);
		md_memcpy(out_str, tmp, result);
		out_str[result] = '\0';
		fixed_result = true;

	fixed_done:
		md_temp_end(temp);
		if (!fixed_result) goto done;
	}

done:
	// Close HDF5 resources
  if (datatype_id != H5I_INVALID_HID) H5Tclose(datatype_id);
	H5Dclose(dataset_id);

	return result;
}

#define H5_MAX_RANK 32

// Writes the extent of each dimension into dims[0 .. rank-1] and returns the rank.
//
// Returns 0 for "not present" and for every failure. Never returns a negative value:
// most call sites test this truthily, and a -1 would read as success.
static int h5_read_dataset_dims(size_t* dims, int max_dims, hid_t file_id, const char* field_name) {
	MD_ASSERT(dims);

	if (max_dims <= 0 || max_dims > H5_MAX_RANK) {
		MD_LOG_ERROR("Invalid max_dims (%i) requested for H5 dataset: '%s'", max_dims, field_name);
		return 0;
	}

	if (!h5_link_exists(file_id, field_name)) {
		return 0;
	}

	// Open the dataset
	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return 0;
	}

	int   result   = 0;
	hid_t space_id = H5Dget_space(dataset_id);
	if (space_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to query H5 dataspace for dataset: '%s'", field_name);
		goto done;
	}

	int ndim = H5Sget_simple_extent_ndims(space_id);
	if (ndim < 0) {
		MD_LOG_ERROR("Failed to get number of dimensions for H5 dataset: '%s'", field_name);
		goto done;
	}

	if (ndim > max_dims) {
		MD_LOG_ERROR("H5 dataset '%s' has rank %i, caller supplied room for %i", field_name, ndim, max_dims);
		goto done;
	}

	// hsize_t is always 64-bit while size_t is not, so read into a correctly typed
	// buffer and widen/narrow explicitly rather than aliasing the caller's array.
	hsize_t extent[H5_MAX_RANK] = {0};
	ndim = H5Sget_simple_extent_dims(space_id, extent, NULL);
	if (ndim < 0) {
		MD_LOG_ERROR("Failed to get dimensions for H5 dataset: '%s'", field_name);
		goto done;
	}

	for (int i = 0; i < ndim; ++i) {
		if (extent[i] > (hsize_t)SIZE_MAX) {
			MD_LOG_ERROR("H5 dataset '%s' dimension %i does not fit in size_t", field_name, i);
			goto done;
		}
		dims[i] = (size_t)extent[i];
	}

	result = ndim;

done:
	if (space_id != H5I_INVALID_HID) H5Sclose(space_id);
	H5Dclose(dataset_id);

	return result;
}

static bool h5_check_dataset_exists(hid_t file_id, const char* field_name) {
	return h5_link_exists(file_id, field_name);
}

// Reads a string attribute into a caller-supplied buffer, always null terminated
// and always truncated to fit. Returns false if the attribute is absent, is not a
// string, or cannot be read; every handle opened here is released on every path.
//
// The size check on the fixed-length branch matters: the stored size is whatever
// the writer chose, so reading it straight into the destination overflows for any
// attribute longer than the caller's buffer.
static bool h5_read_string_attribute(char* out_buf, size_t out_cap, hid_t obj_id, const char* attr_name) {
	MD_ASSERT(out_buf);
	MD_ASSERT(out_cap > 0);
	out_buf[0] = '\0';

	// htri_t: negative on error, and negative is truthy.
	if (H5Aexists(obj_id, attr_name) <= 0) {
		return false;
	}

	hid_t attr_id = H5Aopen(obj_id, attr_name, H5P_DEFAULT);
	if (attr_id == H5I_INVALID_HID) {
		return false;
	}

	bool  result    = false;
	hid_t attr_type = H5Aget_type(attr_id);
	if (attr_type == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to query type of attribute '%s'", attr_name);
		goto done;
	}

	if (H5Tget_class(attr_type) != H5T_STRING) {
		MD_LOG_ERROR("Attribute '%s' is not a string", attr_name);
		goto done;
	}

	if (H5Tis_variable_str(attr_type)) {
		char* var_str = NULL;
		if (H5Aread(attr_id, attr_type, &var_str) < 0) {
			MD_LOG_ERROR("Failed to read variable-length string attribute '%s'", attr_name);
			goto done;
		}
		// On success HDF5 may still hand back NULL for an empty string.
		if (var_str) {
			const size_t len = MD_MIN(strlen(var_str), out_cap - 1);
			md_memcpy(out_buf, var_str, len);
			out_buf[len] = '\0';
			H5free_memory(var_str);
		}
		result = true;
	} else {
		const size_t size = H5Tget_size(attr_type);
		if (size == 0) {
			MD_LOG_ERROR("Attribute '%s' has zero size", attr_name);
			goto done;
		}

		// Fixed-length strings are not necessarily null terminated.
		md_temp_scope_t temp = md_temp_begin();
		char* tmp = md_temp_alloc(temp, size + 1);
		if (tmp) {
			md_memset(tmp, 0, size + 1);
			if (H5Aread(attr_id, attr_type, tmp) >= 0) {
				const size_t len = MD_MIN(strnlen(tmp, size), out_cap - 1);
				md_memcpy(out_buf, tmp, len);
				out_buf[len] = '\0';
				result = true;
			} else {
				MD_LOG_ERROR("Failed to read fixed-length string attribute '%s'", attr_name);
			}
		}
		md_temp_end(temp);
	}

done:
	if (attr_type != H5I_INVALID_HID) H5Tclose(attr_type);
	H5Aclose(attr_id);
	return result;
}

// Forces a square AO-basis matrix symmetric when it is not already, to tolerance. Returns true when it
// already was; the largest deviation and the largest element are reported either way, so a caller can
// say what it found.
//
// Consumers of AO density matrices in this codebase read only the upper triangle, so an asymmetric
// matrix is not merely inaccurate -- half of it is discarded without a trace. The SCF and transition
// densities are symmetric by construction; density properties are a generic pass-through from the
// file, and nothing else checks them.
static bool vlx_symmetrize(double* mat, size_t dim, double* out_max_asym, double* out_max_abs) {
	MD_ASSERT(mat);

	double max_asym = 0.0;
	double max_abs  = 0.0;
	for (size_t i = 0; i < dim; ++i) {
		for (size_t j = i + 1; j < dim; ++j) {
			const double a = mat[i * dim + j];
			const double b = mat[j * dim + i];
			max_asym = MD_MAX(max_asym, fabs(a - b));
			max_abs  = MD_MAX(max_abs, MD_MAX(fabs(a), fabs(b)));
		}
	}
	if (out_max_asym) *out_max_asym = max_asym;
	if (out_max_abs)  *out_max_abs  = max_abs;

	// Scale-relative, so this does not fire on accumulated rounding in a large matrix.
	const double tolerance = 1.0e-10 * (max_abs > 0.0 ? max_abs : 1.0);
	if (max_asym <= tolerance) {
		return true;
	}

	for (size_t i = 0; i < dim; ++i) {
		for (size_t j = i + 1; j < dim; ++j) {
			const double value = 0.5 * (mat[i * dim + j] + mat[j * dim + i]);
			mat[i * dim + j] = value;
			mat[j * dim + i] = value;
		}
	}
	return false;
}

typedef bool (*h5_group_visit_cb_t)(vlx_t* vlx, hid_t group_handle, const char* group_path, void* user_data);

// Guards against pathological or cyclic (soft/external link) hierarchies. VeloxChem
// files nest a handful of levels; anything deeper is not something we should follow.
#define H5_MAX_GROUP_DEPTH 32

static bool h5_visit_groups_recursive_impl(vlx_t* vlx, hid_t group_handle, const char* group_path, h5_group_visit_cb_t callback, void* user_data, int depth) {
	MD_ASSERT(vlx);
	MD_ASSERT(group_path);
	MD_ASSERT(callback);

	if (!callback(vlx, group_handle, group_path, user_data)) {
		return false;
	}

	if (depth >= H5_MAX_GROUP_DEPTH) {
		MD_LOG_ERROR("HDF5 group nesting exceeds %i levels at '%s', not descending further", H5_MAX_GROUP_DEPTH, group_path);
		return true;
	}

	H5G_info_t info = { 0 };
	if (H5Gget_info(group_handle, &info) < 0) {
		MD_LOG_ERROR("Failed to get group info when traversing HDF5 groups");
		return false;
	}

	char name_buf[256];
	for (hsize_t i = 0; i < info.nlinks; ++i) {
		// H5Gget_objname_by_idx / H5Gget_objtype_by_idx are the deprecated 1.6 API and
		// are compiled out when HDF5 is built without the compatibility layer.
		// H5Lget_name_by_idx returns the length excluding the terminator, or negative.
		const ssize_t name_len = H5Lget_name_by_idx(group_handle, ".", H5_INDEX_NAME, H5_ITER_INC, i, name_buf, sizeof(name_buf), H5P_DEFAULT);
		if (name_len < 0) {
			continue;
		}
		if ((size_t)name_len >= sizeof(name_buf)) {
			// Truncated: opening the shortened name would resolve to the wrong object.
			MD_LOG_ERROR("Skipping HDF5 link under '%s' whose name exceeds %zu characters", group_path, sizeof(name_buf) - 1);
			continue;
		}

		if (h5_get_object_type(group_handle, name_buf) != H5I_GROUP) {
			continue;
		}

		hid_t child_group = H5Gopen(group_handle, name_buf, H5P_DEFAULT);
		if (child_group == H5I_INVALID_HID) {
			continue;
		}

		char child_path[512];
		if (strcmp(group_path, "/") == 0) {
			md_snprintf(child_path, sizeof(child_path), "/%s", name_buf);
		} else {
			md_snprintf(child_path, sizeof(child_path), "%s/%s", group_path, name_buf);
		}

		bool result = h5_visit_groups_recursive_impl(vlx, child_group, child_path, callback, user_data, depth + 1);
		H5Gclose(child_group);
		if (!result) {
			return false;
		}
	}

	return true;
}

static bool h5_visit_groups_recursive(vlx_t* vlx, hid_t group_handle, const char* group_path, h5_group_visit_cb_t callback, void* user_data) {
	return h5_visit_groups_recursive_impl(vlx, group_handle, group_path, callback, user_data, 0);
}

static bool h5_read_dataset_data(void* out_data, size_t num_samples, hid_t file_id, hid_t mem_type_id, const char* field_name) {
	MD_ASSERT(out_data);

	if (!h5_link_exists(file_id, field_name)) {
		return false;
	}

	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return false;
	}

	bool result = false;
	hid_t space_id = H5Dget_space(dataset_id);
	if (space_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 space");
		goto done;
	}

	const hssize_t num_points = H5Sget_simple_extent_npoints(space_id);
	if (num_points < 0) {
		MD_LOG_ERROR("Failed to query element count for H5 dataset: '%s'", field_name);
		goto done;
	}

	if ((hsize_t)num_points != (hsize_t)num_samples) {
		MD_LOG_ERROR("Unexpected number of points reading H5 dataset '%s', got %llu, expected %zu",
			field_name, (unsigned long long)num_points, num_samples);
		goto done;
	}

	herr_t status = H5Dread(dataset_id, mem_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_data);

	if (status < 0) {
		MD_LOG_ERROR("Failed to read H5 dataset: '%s'", field_name);
		goto done;
	}

	result = true;
done:
	H5Sclose(space_id);
	H5Dclose(dataset_id);

    return result;
}

// Reads an HDF5 dataset STRAIGHT INTO the storage the attribute table just reserved. No staging
// array in between: the table is where the values are going, so it is where they are read.
//
// Publishes nothing when the dataset is absent or unreadable, and leaves nothing behind when a read
// fails halfway - an absent path is how a consumer learns a file did not carry something, so a
// half filled attribute would be worse than none.
static bool vlx_publish_h5(md_system_t* sys, hid_t handle, const char* dataset, md_str_t path, md_str_t label,
						   md_unit_t unit, md_attribute_format_t format) {
	MD_ASSERT(sys);

	const size_t count = md_attribute_element_count(&format);
	if (count == 0 || !h5_check_dataset_exists(handle, dataset)) {
		return false;
	}

	md_attribute_id_t id = md_qm_publish(sys, path, label, unit, format, NULL, 0);
	if (id == MD_ATTRIBUTE_INVALID) {
		return false;
	}

	void* dst = md_attributes_data(&sys->attributes, id, format.type);
	if (!dst || !h5_read_dataset_data(dst, count, handle, H5T_NATIVE_DOUBLE, dataset)) {
		md_attributes_remove(&sys->attributes, id);
		return false;
	}
	return true;
}

// rank 1 {count}, one f64 per entry.
static bool vlx_publish_h5_series(md_system_t* sys, hid_t handle, const char* dataset, md_str_t path, md_str_t label,
								  md_unit_t unit, size_t count) {
	md_attribute_format_t format = {
		.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = { (uint32_t)count },
	};
	return vlx_publish_h5(sys, handle, dataset, path, label, unit, format);
}

// rank 2 {rows,cols}, row major with cols fastest - the layout the datasets are stored in, so this
// is a straight read and never a rearrangement.
static bool vlx_publish_h5_matrix(md_system_t* sys, hid_t handle, const char* dataset, md_str_t path, md_str_t label,
								  md_unit_t unit, size_t rows, size_t cols) {
	md_attribute_format_t format = {
		.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 2, .shape = { (uint32_t)rows, (uint32_t)cols },
	};
	return vlx_publish_h5(sys, handle, dataset, path, label, unit, format);
}

// A single f64 from a scalar dataset, published as rank 0.
static bool vlx_publish_h5_scalar(md_system_t* sys, hid_t handle, const char* dataset, md_str_t path, md_str_t label, md_unit_t unit) {
	double value = 0.0;
	if (!h5_check_dataset_exists(handle, dataset) || !h5_read_scalar(&value, handle, H5T_NATIVE_DOUBLE, dataset)) {
		return false;
	}
	md_qm_publish_scalar(sys, path, label, unit, value);
	return true;
}

// HDF5 has no native complex type. h5py stores numpy complex arrays as a compound type with two
// floating point members, named 'r' and 'i' by default (configurable via h5py's 'complex_names'),
// laid out as interleaved (re, im) pairs on disk.
//
// This reads such a dataset and splits it into two separate, tightly packed arrays of doubles.
// HDF5 does the de-interleaving for us: a memory datatype that declares only one of the two members
// makes H5Dread gather just that component, so no interleaved temporary buffer is needed.
//
// out_real and out_imag must each hold num_samples doubles. Either may be NULL to skip that
// component. Plain (non-compound) real datasets are also accepted, in which case out_imag is zeroed.
static bool h5_read_complex_dataset_split(double* out_real, double* out_imag, size_t num_samples, hid_t file_id, const char* field_name) {
	if (!h5_link_exists(file_id, field_name)) {
		return false;
	}

	hid_t dataset_id = H5Dopen(file_id, field_name, H5P_DEFAULT);
	if (dataset_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 dataset: '%s'", field_name);
		return false;
	}

	bool  result       = false;
	hid_t space_id     = H5I_INVALID_HID;
	hid_t file_type_id = H5I_INVALID_HID;
	hid_t real_type_id = H5I_INVALID_HID;
	hid_t imag_type_id = H5I_INVALID_HID;
	char* member_name[2] = { NULL, NULL };

	space_id = H5Dget_space(dataset_id);
	if (space_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open H5 space for dataset: '%s'", field_name);
		goto done;
	}

	hsize_t num_points = H5Sget_simple_extent_npoints(space_id);
	if (num_points != (hsize_t)num_samples) {
		MD_LOG_ERROR("Unexpected number of points when reading dataset '%s', got %i, expected %i", field_name, (int)num_points, (int)num_samples);
		goto done;
	}

	file_type_id = H5Dget_type(dataset_id);
	if (file_type_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to get H5 datatype for dataset: '%s'", field_name);
		goto done;
	}

	if (H5Tget_class(file_type_id) != H5T_COMPOUND) {
		// Not stored as complex, treat the data as purely real.
		if (out_real) {
			if (H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_real) < 0) {
				MD_LOG_ERROR("An error occured when reading H5 dataset: '%s'", field_name);
				goto done;
			}
		}
		if (out_imag) {
			md_memset(out_imag, 0, num_samples * sizeof(double));
		}
		result = true;
		goto done;
	}

	if (H5Tget_nmembers(file_type_id) != 2) {
		MD_LOG_ERROR("Expected 2 members in the compound H5 datatype of dataset '%s'", field_name);
		goto done;
	}

	// The member names depend on how the file was written, so query them instead of assuming 'r'/'i'.
	member_name[0] = H5Tget_member_name(file_type_id, 0);
	member_name[1] = H5Tget_member_name(file_type_id, 1);
	if (!member_name[0] || !member_name[1]) {
		MD_LOG_ERROR("Failed to get the compound member names of H5 dataset: '%s'", field_name);
		goto done;
	}

	// Members are conventionally ordered (real, imaginary), but do not rely on it.
	int real_idx = (member_name[0][0] == 'i' || member_name[0][0] == 'I') ? 1 : 0;
	int imag_idx = 1 - real_idx;

	if (out_real) {
		real_type_id = H5Tcreate(H5T_COMPOUND, sizeof(double));
		if (real_type_id == H5I_INVALID_HID || H5Tinsert(real_type_id, member_name[real_idx], 0, H5T_NATIVE_DOUBLE) < 0) {
			MD_LOG_ERROR("Failed to create a memory datatype for the real part of H5 dataset: '%s'", field_name);
			goto done;
		}
		if (H5Dread(dataset_id, real_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_real) < 0) {
			MD_LOG_ERROR("An error occured when reading the real part of H5 dataset: '%s'", field_name);
			goto done;
		}
	}

	if (out_imag) {
		imag_type_id = H5Tcreate(H5T_COMPOUND, sizeof(double));
		if (imag_type_id == H5I_INVALID_HID || H5Tinsert(imag_type_id, member_name[imag_idx], 0, H5T_NATIVE_DOUBLE) < 0) {
			MD_LOG_ERROR("Failed to create a memory datatype for the imaginary part of H5 dataset: '%s'", field_name);
			goto done;
		}
		if (H5Dread(dataset_id, imag_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_imag) < 0) {
			MD_LOG_ERROR("An error occured when reading the imaginary part of H5 dataset: '%s'", field_name);
			goto done;
		}
	}

	result = true;
done:
	if (member_name[0]) H5free_memory(member_name[0]);
	if (member_name[1]) H5free_memory(member_name[1]);
	if (real_type_id != H5I_INVALID_HID) H5Tclose(real_type_id);
	if (imag_type_id != H5I_INVALID_HID) H5Tclose(imag_type_id);
	if (file_type_id != H5I_INVALID_HID) H5Tclose(file_type_id);
	if (space_id     != H5I_INVALID_HID) H5Sclose(space_id);
	H5Dclose(dataset_id);

	return result;
}

static bool h5_read_atomic_properties_in_group(vlx_t* vlx, hid_t group_handle, const char* group_path, void* user_data) {
	(void)group_path;
	(void)user_data;

	H5G_info_t info = { 0 };
	if (H5Gget_info(group_handle, &info) < 0) {
		MD_LOG_ERROR("Failed to get group info when reading atomic properties");
		return false;
	}

	char name_buf[256];
	for (hsize_t link_idx = 0; link_idx < info.nlinks; ++link_idx) {
		ssize_t size = H5Gget_objname_by_idx(group_handle, link_idx, name_buf, sizeof(name_buf));
		if (size < 0) {
			continue;
		}
		H5G_obj_t type = H5Gget_objtype_by_idx(group_handle, link_idx);

		// Ensure that the type is a dataset, if not we skip
		if (type != H5G_DATASET) {
			continue;
		}
		hid_t dataset_id = H5Dopen(group_handle, name_buf, H5P_DEFAULT);
		if (dataset_id == H5I_INVALID_HID) {
			continue;
		}

		// The presence of this attribute is what marks a dataset as an atomic property.
		// A dataset that lacks it, or whose attribute is unreadable, is simply skipped
		// rather than aborting the whole traversal.
		char property_label[256] = { 0 };
		if (!h5_read_string_attribute(property_label, sizeof(property_label), dataset_id, "atomic_property")) {
			H5Dclose(dataset_id);
			continue;
		}

		if (property_label[0] == '\0') {
			// Not an error, just use the field name as the property label
			md_snprintf(property_label, sizeof(property_label), "%s", name_buf);
		}

		// We have a property label, we attempt to read the dataset as an array of doubles with the length of number of atoms
		hid_t space_id = H5Dget_space(dataset_id);
		if (space_id == H5I_INVALID_HID) {
			MD_LOG_ERROR("Failed to get dataspace for dataset '%s'", name_buf);
			goto done;
		}

		int num_dims = H5Sget_simple_extent_ndims(space_id);
		if (num_dims < 0) {
			MD_LOG_ERROR("Failed to get number of dimensions for dataset '%s'", name_buf);
			H5Sclose(space_id);
			goto done;
		}
		if (num_dims < 1 || num_dims > 2) {
			MD_LOG_ERROR("Unsupported rank for atomic property dataset '%s', expected 1 or 2, got %i", name_buf, num_dims);
			H5Sclose(space_id);
			goto done;
		}

		size_t dims[2] = { 0 };
		H5Sget_simple_extent_dims(space_id, (hsize_t*)dims, 0);

		// We expect the inner most dimension to be the number of atoms. Otherwise we skip.
		if (dims[num_dims - 1] != vlx->number_of_atoms) {
			MD_LOG_ERROR("Unexpected size of innermost dimension for atomic property dataset '%s', expected %zu, got %zu", name_buf, vlx->number_of_atoms, dims[num_dims - 1]);
			H5Sclose(space_id);
			continue;
		}

		size_t num_points = H5Sget_simple_extent_npoints(space_id);
		
		H5Sclose(space_id);

		// Published straight into the system's attribute table, with the dataset read into the
		// storage the table just reserved. The dimensions are kept exactly as the dataspace reported
		// them: this reader only accepts a dataset whose INNERMOST dimension is the atom count,
		// which is the attribute convention that the atom axis is the last index axis. So a plain
		// per atom property is rank 1 {N} and one with variants (excited states, spins, whatever the
		// file meant) is rank 2 {S,N}, with scalar values in both cases.
		//
		// The path is built from the DATASET NAME, not from the label: a label is display text that
		// two datasets are free to share, and the path is the property's identity.
		char path_buf[256];
		md_str_t name = md_str_from_cstr(name_buf);
		md_str_t path = md_qm_attribute_path(path_buf, sizeof(path_buf), MD_STR_LIT("atom"), name);
		if (md_str_empty(path)) {
			H5Dclose(dataset_id);
			continue;
		}

		// When the system holds an embedding's sites as well (vlx_system_append_mm) its atom axis runs
		// past the file's: the QM atoms first, then the sites, which carry NAN - the table's mark for
		// "no value for this atom". An ESP charge of a site that was never part of the fit is not
		// zero, it is not there.
		const size_t num_qm_atoms  = vlx->number_of_atoms;
		const size_t num_sys_atoms = vlx->mm.in_system ? num_qm_atoms + vlx->mm.count : num_qm_atoms;

		md_attribute_format_t format = {
			.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = (uint32_t)num_dims,
		};
		for (int d = 0; d < num_dims; ++d) {
			format.shape[d] = (uint32_t)dims[d];
		}
		format.shape[num_dims - 1] = (uint32_t)num_sys_atoms;

		// The label is what the file called it for a human; when it is the dataset name there is
		// nothing for it to add, and an absent label is a valid state.
		md_str_t label = md_str_eq(md_str_from_cstr(property_label), name) ? (md_str_t){0} : md_alloc_str(vlx->arena, md_str_from_cstr(property_label));

		md_attribute_id_t id = md_qm_publish(vlx->sys, path, label, md_unit_none(), format, NULL, 0);
		double* dst = id != MD_ATTRIBUTE_INVALID ? (double*)md_attributes_data(&vlx->sys->attributes, id, MD_ATTRIBUTE_TYPE_F64) : NULL;
		if (!dst) {
			if (id != MD_ATTRIBUTE_INVALID) md_attributes_remove(&vlx->sys->attributes, id);
			H5Dclose(dataset_id);
			continue;
		}

		herr_t status = -1;
		if (num_sys_atoms == num_qm_atoms) {
			status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, dst);
		} else {
			// H5S_ALL writes the whole dataset, so it is read into storage of exactly its size and
			// spread out row by row from there.
			md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
			double* src = md_temp_alloc_array(temp, double, num_points);
			status = src ? H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, src) : -1;
			if (status >= 0) {
				const size_t num_rows = num_points / num_qm_atoms;
				for (size_t r = 0; r < num_rows; ++r) {
					double* row = dst + r * num_sys_atoms;
					md_memcpy(row, src + r * num_qm_atoms, sizeof(double) * num_qm_atoms);
					for (size_t i = num_qm_atoms; i < num_sys_atoms; ++i) {
						row[i] = NAN;
					}
				}
			}
			md_temp_end(temp);
		}
		if (status < 0) {
			MD_LOG_ERROR("Failed to read data for atomic property dataset '%s'", name_buf);
			md_attributes_remove(&vlx->sys->attributes, id);
			goto done;
		}
	done:
		// The attribute handles are owned and released by h5_read_string_attribute().
		H5Dclose(dataset_id);
	}
	return true;
}

// Where the values of a dataset are in the file, when they are one contiguous run of IEEE floats:
// contiguous storage, with its space allocated. VLX_RAW_NONE, and *out_offset -1, otherwise.
static vlx_raw_t vlx_h5_raw_location(int64_t* out_offset, hid_t dset) {
	MD_ASSERT(out_offset);
	*out_offset = -1;

	vlx_raw_t raw = VLX_RAW_NONE;
	hid_t type = H5Dget_type(dset);
	if (type != H5I_INVALID_HID) {
		if      (H5Tequal(type, H5T_IEEE_F64LE) > 0) raw = VLX_RAW_F64LE;
		else if (H5Tequal(type, H5T_IEEE_F64BE) > 0) raw = VLX_RAW_F64BE;
		else if (H5Tequal(type, H5T_IEEE_F32LE) > 0) raw = VLX_RAW_F32LE;
		else if (H5Tequal(type, H5T_IEEE_F32BE) > 0) raw = VLX_RAW_F32BE;
		H5Tclose(type);
	}
	if (raw == VLX_RAW_NONE) {
		return VLX_RAW_NONE;
	}

	hid_t dcpl = H5Dget_create_plist(dset);
	if (dcpl == H5I_INVALID_HID) {
		return VLX_RAW_NONE;
	}
	if (H5Pget_layout(dcpl) == H5D_CONTIGUOUS) {
		const haddr_t addr = H5Dget_offset(dset);
		if (addr != HADDR_UNDEF) {
			*out_offset = (int64_t)addr;
		}
	}
	H5Pclose(dcpl);
	return *out_offset >= 0 ? raw : VLX_RAW_NONE;
}

// What says WHICH calculation a file holds: its nuclear charges, its coordinates and its basis set,
// all at the root. Two files agreeing on these hold the same molecule in the same basis, so their AO
// matrices index the same functions in the same places - which is what a density property read from
// the file later has to be able to rely on. Called holding the HDF5 lock.
static bool vlx_h5_identity(uint64_t* out, hid_t root) {
	MD_ASSERT(out);

	size_t charge_dims[2] = {0};
	size_t coord_dims[2]  = {0};
	const int charge_rank = h5_read_dataset_dims(charge_dims, 2, root, "nuclear_charges");
	const int coord_rank  = h5_read_dataset_dims(coord_dims,  2, root, "atom_coordinates");
	if (charge_rank != 1 || coord_rank != 2 || charge_dims[0] == 0 || coord_dims[0] != charge_dims[0] || coord_dims[1] != 3) {
		return false;
	}

	const size_t num_atoms = charge_dims[0];
	md_temp_scope_t temp = md_temp_begin();
	double* charge = md_temp_alloc_array(temp, double, num_atoms);
	double* coord  = md_temp_alloc_array(temp, double, num_atoms * 3);
	char basis[256];
	const size_t basis_len = h5_read_cstr(basis, sizeof(basis), root, "basis_set");

	bool ok = charge && coord &&
		h5_read_dataset_data(charge, num_atoms,     root, H5T_NATIVE_DOUBLE, "nuclear_charges") &&
		h5_read_dataset_data(coord,  num_atoms * 3, root, H5T_NATIVE_DOUBLE, "atom_coordinates");
	if (ok) {
		uint64_t hash = md_hash64(charge, sizeof(double) * num_atoms, 0);
		hash = md_hash64(coord, sizeof(double) * num_atoms * 3, hash);
		hash = md_hash64(basis, basis_len, hash);
		*out = hash;
	}
	md_temp_end(temp);
	return ok;
}

static bool h5_read_atomic_properties(vlx_t* vlx, hid_t group_handle) {
	return h5_visit_groups_recursive(vlx, group_handle, "/", h5_read_atomic_properties_in_group, NULL);
}

// ---------------------------------------------------------------------------
// The MO coefficients: published, read when asked for
// ---------------------------------------------------------------------------
// VeloxChem stores an orbital set [AO][MO] (older files [MO][AO]) over its spherical AOs, in its own
// AO order (angl -> isph -> atom -> func). Everything downstream wants [MO][AO] over the Cartesian
// AOs that md_gto_basis_t is in, in shell order (angl -> atom -> func -> isph) - see the AO
// CONVENTION block in md_gto.h. md_gto_sph_to_cart_orbitals does all of it at once: it reads the
// file's layout through ao_remap and writes Cartesian rows, so there is no permuted, transposed or
// spherical copy in between. Nothing is read here: the orbitals are a virtual attribute whose provider
// converts the ones asked for as it reads them (vlx_coeff_provide, READ FROM THE FILE ON DEMAND below).
//
// The orbitals are linear in the AOs, so converting them as they are read is exact for everything
// later done with them here (the NTOs and transition densities are built from them, and are linear
// in them as well). A matrix of AO PAIRS is a different matter; see md_gto_sph_to_cart_matrix.
//
// 'out' gets the published shape, [num_mo][Cartesian AOs], and no values. Without a basis set nothing
// AO-indexed can be interpreted, and nothing is published: [num_mo][0].
static md_attribute_id_t vlx_coeff_publish(vlx_t* vlx, hid_t handle, const char* dataset, size_t num_sph, size_t num_mo, bool ao_major,
                                           size_t n_cart, md_str_t path, md_str_t label);

static bool vlx_read_orbitals(vlx_2d_data_t* out, md_attribute_id_t* out_id, vlx_t* vlx, hid_t handle, const char* dataset,
							  const size_t dim[2], size_t num_ao, size_t num_mo, md_str_t path, md_str_t label) {
	MD_ASSERT(out && out_id && vlx && dataset);
	*out_id = MD_ATTRIBUTE_INVALID;
	out->data    = NULL;
	out->size[0] = num_mo;
	out->size[1] = 0;
	if (!vlx->ao_remap) {
		return true;
	}

	md_temp_scope_t temp = md_temp_begin();
	md_gto_basis_t basis = {0};
	const bool fits = vlx_gto_basis_extract(&basis, vlx, md_temp_allocator(temp)) && md_gto_basis_num_sph_ao(&basis) == num_ao;
	const size_t n_cart = fits ? md_gto_basis_num_ao(&basis) : 0;
	md_temp_end(temp);
	if (!fits) {
		MD_LOG_ERROR("%s: the basis set does not span the %zu atomic orbitals the orbitals are over", dataset, num_ao);
		return false;
	}

	// [AO][MO] when the first dimension is the AO one - also for a square matrix, as VeloxChem writes it
	const bool ao_major = dim[0] == num_ao;
	const md_attribute_id_t id = vlx_coeff_publish(vlx, handle, dataset, num_ao, num_mo, ao_major, n_cart, path, label);
	if (id == MD_ATTRIBUTE_INVALID) {
		MD_LOG_ERROR("%s: failed to publish the orbitals as '" MD_STR_FMT "'", dataset, MD_STR_ARG(path));
		return false;
	}
	out->size[1] = n_cart;
	*out_id = id;
	return true;
}

static bool validate_square_matrix_dims(const vlx_2d_data_t* data, const char* label) {
	MD_ASSERT(data);
	MD_ASSERT(label);

	if (data->size[0] == 0 || data->size[1] == 0) {
		MD_LOG_ERROR("%s matrix has invalid dimensions [%zu x %zu]", label, data->size[0], data->size[1]);
		return false;
	}
	if (data->size[0] != data->size[1]) {
		MD_LOG_ERROR("%s matrix must be square, got [%zu x %zu]", label, data->size[0], data->size[1]);
		return false;
	}
	return true;
}

static bool infer_num_mo_from_coeff_dims(size_t* num_mo, const size_t coeff_dim[2], size_t num_ao, const char* label) {
	MD_ASSERT(num_mo);
	MD_ASSERT(coeff_dim);
	MD_ASSERT(label);

	if (coeff_dim[0] == 0 || coeff_dim[1] == 0) {
		MD_LOG_ERROR("%s coefficient matrix has invalid dimensions [%zu x %zu]", label, coeff_dim[0], coeff_dim[1]);
		return false;
	}

	if (coeff_dim[0] == num_ao) {
		*num_mo = coeff_dim[1];
		return true;
	}
	if (coeff_dim[1] == num_ao) {
		*num_mo = coeff_dim[0];
		return true;
	}

	MD_LOG_ERROR("%s coefficient matrix [%zu x %zu] does not contain AO dimension %zu", label, coeff_dim[0], coeff_dim[1], num_ao);
	return false;
}

static bool validate_orbital_canonical_layout(const vlx_orbital_t* orb, size_t num_ao, const char* label) {
	MD_ASSERT(orb);
	MD_ASSERT(label);

	if (orb->coefficients.size[1] > 0) {
		const size_t num_mo = orb->coefficients.size[0];
		if (num_mo == 0 || orb->coefficients.size[1] != num_ao) {
			MD_LOG_ERROR("%s coefficient matrix is not in canonical [MO x AO] layout, got [%zu x %zu], expected [num_mo x %zu]", label, orb->coefficients.size[0], orb->coefficients.size[1], num_ao);
			return false;
		}
		if (orb->energy.data && orb->energy.size != num_mo) {
			MD_LOG_ERROR("%s energy vector length mismatch, expected %zu, got %zu", label, num_mo, orb->energy.size);
			return false;
		}
		if (orb->occupancy.data && orb->occupancy.size != num_mo) {
			MD_LOG_ERROR("%s occupancy vector length mismatch, expected %zu, got %zu", label, num_mo, orb->occupancy.size);
			return false;
		}
	}

	return true;
}

// The orbitals in canonical [MO x AO] layout over the Cartesian AOs of the basis set
static bool validate_scf_canonical_layout(const vlx_t* vlx) {
	MD_ASSERT(vlx);
	const size_t num_ao = vlx_basis_num_cart_ao(vlx);
	if (num_ao == 0) {
		return true;
	}
	if (!validate_orbital_canonical_layout(&vlx->scf.alpha, num_ao, "Alpha orbital")) {
		return false;
	}
	if (vlx->scf.type == VLX_SCF_UNRESTRICTED && !validate_orbital_canonical_layout(&vlx->scf.beta, num_ao, "Beta orbital")) {
		return false;
	}
	return true;
}

// Defined with the embedding environment, whose sites it maps onto
static void vlx_publish_induced_dipoles(const vlx_t* vlx, hid_t scf_handle);

// The GOSTSHYP cavity (scf/gostshyp_*), defined beside the induced dipoles
static void vlx_publish_gostshyp(const vlx_t* vlx, hid_t scf_handle);
// The C-PCM cavity and its surface charges (scf/cpcm_*), defined after the GOSTSHYP cavity
static void vlx_publish_cpcm(const vlx_t* vlx, hid_t scf_handle);

static bool h5_read_scf_data(vlx_t* vlx, hid_t handle) {
	md_system_t* sys = vlx->sys;
	char scf_type[64] = {0};
	if (!h5_read_cstr(scf_type, sizeof(scf_type), handle, "scf_type")) {
		return false;
	}

	if (md_str_eq_cstr(MD_STR_LIT("restricted"), scf_type)) {
		vlx->scf.type = VLX_SCF_RESTRICTED;
	} else if (md_str_eq_cstr(MD_STR_LIT("restricted_openshell"), scf_type)) {
		vlx->scf.type = VLX_SCF_RESTRICTED_OPENSHELL;
	} else if (md_str_eq_cstr(MD_STR_LIT("unrestricted"), scf_type)) {
		vlx->scf.type = VLX_SCF_UNRESTRICTED;
	} else {
		vlx->scf.type = VLX_SCF_UNKNOWN;
		MD_LOG_ERROR("Unrecognized scf type present in h5 scf section: '%s'", scf_type);
		return false;
	}

	if (!h5_read_scalar(&vlx->scf.energy, handle, H5T_NATIVE_DOUBLE, "scf_energy")) {
		return false;
	}

	size_t dim[2];
	h5_read_dataset_dims(dim, 2, handle, "C_alpha");

	// The basis set says what the AO dimension is - vlx_resolve_basis_set has run by now - and the
	// coefficients have to span it (infer_num_mo_from_coeff_dims). When they do not, the basis file that
	// was found is not the one the calculation used, and every orbital would be evaluated against the
	// wrong functions. Without a basis set, D_alpha's dimension (its metadata only) stands in.
	size_t num_ao = vlx->num_sph_ao;
	if (num_ao == 0) {
		size_t den_dim[2] = {0};
		h5_read_dataset_dims(den_dim, 2, handle, "D_alpha");
		if (!validate_square_matrix_dims(&(vlx_2d_data_t){ .size = {den_dim[0], den_dim[1]}, .data = NULL }, "Alpha density")) {
			return false;
		}
		num_ao = den_dim[0];
	}
	size_t num_mo = 0;
	if (!infer_num_mo_from_coeff_dims(&num_mo, dim, num_ao, "Alpha coefficient")) {
		return false;
	}

	md_array_resize(vlx->scf.alpha.energy.data, num_mo, vlx->arena);
	vlx->scf.alpha.energy.size = num_mo;

	md_array_resize(vlx->scf.alpha.occupancy.data, num_mo, vlx->arena);
	vlx->scf.alpha.occupancy.size = num_mo;

	// Extract alpha data
	md_attribute_id_t alpha_coeff_id = MD_ATTRIBUTE_INVALID;
	if (!vlx_read_orbitals(&vlx->scf.alpha.coefficients, &alpha_coeff_id, vlx, handle, "C_alpha", dim, num_ao, num_mo,
						   MD_STR_LIT("orbital/alpha/coefficient"), MD_STR_LIT("Alpha Coefficient"))) {
		return false;
	}
	if (!h5_read_dataset_data(vlx->scf.alpha.energy.data, md_array_size(vlx->scf.alpha.energy.data), handle, H5T_NATIVE_DOUBLE, "E_alpha")) {
		return false;
	}
	if (!h5_read_dataset_data(vlx->scf.alpha.occupancy.data, md_array_size(vlx->scf.alpha.occupancy.data), handle, H5T_NATIVE_DOUBLE, "occ_alpha")) {
		return false;
	}

	if (vlx->scf.type == VLX_SCF_UNRESTRICTED) {
		size_t beta_dim[2];
		h5_read_dataset_dims(beta_dim, 2, handle, "C_beta");
		size_t beta_num_mo = 0;
		if (!infer_num_mo_from_coeff_dims(&beta_num_mo, beta_dim, num_ao, "Beta coefficient")) {
			return false;
		}

		md_array_resize(vlx->scf.beta.energy.data, beta_num_mo, vlx->arena);
		vlx->scf.beta.energy.size = beta_num_mo;

		md_array_resize(vlx->scf.beta.occupancy.data, beta_num_mo, vlx->arena);
		vlx->scf.beta.occupancy.size = beta_num_mo;

		// Extract beta data
		md_attribute_id_t beta_coeff_id = MD_ATTRIBUTE_INVALID;
		if (!vlx_read_orbitals(&vlx->scf.beta.coefficients, &beta_coeff_id, vlx, handle, "C_beta", beta_dim, num_ao, beta_num_mo,
							   MD_STR_LIT("orbital/beta/coefficient"), MD_STR_LIT("Beta Coefficient"))) {
			return false;
		}
		if (!h5_read_dataset_data(vlx->scf.beta.energy.data, md_array_size(vlx->scf.beta.energy.data), handle, H5T_NATIVE_DOUBLE, "E_beta")) {
			return false;
		}
		if (!h5_read_dataset_data(vlx->scf.beta.occupancy.data, md_array_size(vlx->scf.beta.occupancy.data), handle, H5T_NATIVE_DOUBLE, "occ_beta")) {
			return false;
		}
	} else {
		// Shallow copy fields from Alpha. One set of orbitals: beta's coefficients are a second name
		// for alpha's, so a restricted calculation has an orbital/beta/coefficient for anyone to read.
		md_memcpy(&vlx->scf.beta, &vlx->scf.alpha, sizeof(vlx_orbital_t));
		if (alpha_coeff_id != MD_ATTRIBUTE_INVALID) {
			md_qm_alias(sys, alpha_coeff_id, MD_STR_LIT("orbital/beta/coefficient"));
		}
		if (vlx->scf.type == VLX_SCF_RESTRICTED_OPENSHELL) {
			vlx->scf.beta.occupancy.data = 0;
			md_array_resize(vlx->scf.beta.occupancy.data, vlx->scf.beta.occupancy.size, vlx->arena);
			if (!h5_read_dataset_data(vlx->scf.beta.occupancy.data, md_array_size(vlx->scf.beta.occupancy.data), handle, H5T_NATIVE_DOUBLE, "occ_beta")) {
				return false;
			}
		}
	}

	// The overlap is not read (see vlx_scf_t); where the file has one, it has to span the same AOs
	if (h5_link_exists(handle, "S")) {
		size_t s_dim[2] = {0};
		h5_read_dataset_dims(s_dim, 2, handle, "S");
		if (s_dim[0] != num_ao || s_dim[1] != num_ao) {
			MD_LOG_ERROR("SCF overlap/AO dimension mismatch, the basis spans %zu AOs and the overlap is [%zu x %zu]", num_ao, s_dim[0], s_dim[1]);
			return false;
		}
	}

	// The ground state dipole moment is not present in all versions
	vlx->scf.has_ground_state_dipole_moment = h5_read_dataset_data(&vlx->scf.ground_state_dipole_moment, 3, handle, H5T_NATIVE_DOUBLE, "dipole_moment");
	if (!vlx->scf.has_ground_state_dipole_moment) {
		vlx->scf.ground_state_dipole_moment = (md_double3_t){0};
	}

	// The embedding's induced dipoles, when the run kept them. The system exists by now, and with it
	// the environment's sites as atoms, when they were added.
	vlx_publish_induced_dipoles(vlx, handle);

	// A run under pressure (GOSTSHYP): the tesserae of its cavity and their Gaussians
	vlx_publish_gostshyp(vlx, handle);

	// A run in a continuum solvent (C-PCM): the tesserae of its cavity and their charges
	vlx_publish_cpcm(vlx, handle);

	// NOTE: H5Lexists returns htri_t -- negative on error, which is truthy. Test
	// explicitly, or a failed lookup is taken as "present" and the read proceeds.
	// The convergence history: one value per iteration, per quantity, straight into the table. Two
	// layouts in the wild - a group per iteration holding five scalars, or five flat datasets - and
	// both end up as the same five {I} attributes.
	static const struct { const char* group_field; const char* flat_field; const char* path; const char* label; bool hartree; } history[] = {
		{ "energy",        "scf_history_energy",        "vlx/scf/history/energy",        "Energy",              true  },
		{ "diff_energy",   "scf_history_diff_energy",   "vlx/scf/history/energy_diff",   "Energy Difference",   true  },
		{ "diff_density",  "scf_history_diff_density",  "vlx/scf/history/density_diff",  "Density Difference",  false },
		{ "gradient_norm", "scf_history_gradient_norm", "vlx/scf/history/gradient_norm", "Gradient Norm",       false },
		{ "max_gradient",  "scf_history_max_gradient",  "vlx/scf/history/max_gradient",  "Max Gradient",        false },
	};

	// NOTE: H5Lexists returns htri_t -- negative on error, which is truthy. Test
	// explicitly, or a failed lookup is taken as "present" and the read proceeds.
	if (h5_link_exists(handle, "scf_history")) {
		// One group per iteration, labelled '0' ... 'N', each holding the five scalars named above.
		hid_t scf_history = H5Gopen(handle, "scf_history", H5P_DEFAULT);
		if (scf_history < 0) {
			return false;
		}

		hsize_t h5_num_links = 0;
		if (H5Gget_num_objs(scf_history, &h5_num_links) < 0) {
			H5Gclose(scf_history);
			return false;
		}
		const size_t num_links = (size_t)h5_num_links;

		// Counted before anything is created, because the attribute's length is its shape and a
		// series cannot be grown after the fact. Groups are counted rather than assumed present, so
		// a file that skips one publishes a shorter history rather than a run of zeros.
		size_t num_iter = 0;
		for (size_t i = 0; i < num_links; ++i) {
			char name_buf[64];
			md_snprintf(name_buf, sizeof(name_buf), "%zu", i);
			if (H5Lexists(scf_history, name_buf, H5P_DEFAULT) > 0) {
				num_iter += 1;
			}
		}

		if (num_iter > 0) {
			md_attribute_format_t format = {
				.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = { (uint32_t)num_iter },
			};
			double* dst[MD_COUNTOF(history)] = {0};
			for (size_t f = 0; f < MD_COUNTOF(history); ++f) {
				md_attribute_id_t id = md_qm_publish(sys, md_str_from_cstr(history[f].path), md_str_from_cstr(history[f].label),
												   history[f].hartree ? md_unit_hartree() : md_unit_none(), format, NULL, 0);
				dst[f] = id != MD_ATTRIBUTE_INVALID ? (double*)md_attributes_data(&sys->attributes, id, MD_ATTRIBUTE_TYPE_F64) : NULL;
				if (!dst[f]) {
					H5Gclose(scf_history);
					return false;
				}
			}

			size_t iter = 0;
			for (size_t i = 0; i < num_links && iter < num_iter; ++i) {
				char name_buf[64];
				md_snprintf(name_buf, sizeof(name_buf), "%zu", i);
				if (H5Lexists(scf_history, name_buf, H5P_DEFAULT) <= 0) {
					continue;
				}
				hid_t iter_group = H5Gopen(scf_history, name_buf, H5P_DEFAULT);
				if (iter_group < 0) {
					H5Gclose(scf_history);
					return false;
				}
				for (size_t f = 0; f < MD_COUNTOF(history); ++f) {
					if (!h5_read_dataset_data(dst[f] + iter, 1, iter_group, H5T_NATIVE_DOUBLE, history[f].group_field)) {
						H5Gclose(iter_group);
						H5Gclose(scf_history);
						return false;
					}
				}
				H5Gclose(iter_group);
				iter += 1;
			}
		}
		H5Gclose(scf_history);
	} else if (h5_link_exists(handle, "scf_history_energy")) {
		size_t scf_hist_len = 0;
		if (!h5_read_dataset_dims(&scf_hist_len, 1, handle, "scf_history_energy")) {
			return false;
		}

		for (size_t f = 0; f < MD_COUNTOF(history); ++f) {
			if (!vlx_publish_h5_series(sys, handle, history[f].flat_field, md_str_from_cstr(history[f].path), md_str_from_cstr(history[f].label),
									   history[f].hartree ? md_unit_hartree() : md_unit_none(), scf_hist_len)) {
				return false;
			}
		}
	}

	// WHICH SCF this was. A consumer can guess from whether the two spin channels share their
	// coefficients and their occupations, and that guess is right until it meets a file where one of
	// the two is missing. The reader knows; this is it saying so, on the same terms as the response
	// and optimisation types. Text rather than an integer so nothing stored depends on this file's
	// internal enum ordering.
	md_qm_publish_str(sys, MD_STR_LIT("vlx/scf/type"), MD_STR_LIT("SCF Type"), vlx_scf_type_str(vlx->scf.type));

	return true;
}

// The occupied/virtual split the response solution vectors are indexed by.
//
// VeloxChem writes num_core/num_valence/num_virtual only for some calculations - none of the files
// in test_data carries them - and without that split a solution vector is an undifferentiated run
// of amplitudes that nothing can be reconstructed from. So when the file is silent, derive it: an
// ordinary valence excitation spans every occupied orbital and every virtual one. The occupied ones
// are the alpha electrons, which the root of the file states outright; the orbitals in all are the
// SCF's when there is an SCF block, and the basis set's AO count when there is not - the same number
// unless the SCF discarded linearly dependent combinations, which the length check below then rejects.
//
// Derived, never assumed: the split has to reproduce the solution vector's own length (amp_count,
// or twice it when the vector carries both X and Y), and it is adopted only when it does. That
// check is what makes this safe for a core excitation, where the file DOES name num_core and the
// derived valence split would be wrong - there, the stored values are kept and this does nothing.
static void vlx_rsp_infer_occupied_virtual_split(vlx_t* vlx) {
	MD_ASSERT(vlx);

	if (vlx->rsp.num_core > 0 || vlx->rsp.num_valence > 0) {
		return;     // the file said so
	}
	const size_t vec_len = vlx->rsp.solution_matrix.size[1];
	if (vlx->rsp.solution_matrix.size[0] == 0 || vec_len == 0) {
		return;
	}

	const size_t nocc   = vlx->number_of_alpha_electrons;
	const size_t num_mo = vlx->scf.alpha.occupancy.size > 0 ? vlx->scf.alpha.occupancy.size : vlx->num_sph_ao;
	if (num_mo == 0) {
		MD_LOG_ERROR("Response data has no occupied/virtual split, and neither SCF orbitals nor a basis set to derive one from");
		return;
	}
	if (nocc >= num_mo) {
		MD_LOG_ERROR("Cannot derive an occupied/virtual split: %zu alpha electrons in %zu orbitals", nocc, num_mo);
		return;
	}
	const size_t nvir = num_mo - nocc;


	if (nocc == 0 || nvir == 0) {
		MD_LOG_ERROR("Cannot derive an occupied/virtual split: %zu of %zu orbitals are occupied", nocc, num_mo);
		return;
	}

	const size_t amp_count = nocc * nvir;
	if (vec_len != amp_count && vec_len != 2 * amp_count) {
		MD_LOG_ERROR("Derived %zu occupied x %zu virtual orbitals, which does not explain a solution vector of %zu values (expected %zu or %zu)",
			nocc, nvir, vec_len, amp_count, 2 * amp_count);
		return;
	}

	vlx->rsp.num_valence = nocc;
	vlx->rsp.num_virtual = nvir;
	MD_LOG_DEBUG("Derived the response occupied/virtual split: %zu x %zu", nocc, nvir);
}

// Where the response eigenvectors are in the response group 'rsp': one dataset per state (S1, S2, ...) or the
// rows of full_solutions_matrix, num_values each. offsets[num_states] is the first byte of each state's values
// when every one of them is a single run of IEEE floats of one encoding (*out_raw), else -1 throughout and
// VLX_RAW_NONE: read them through HDF5. False when a state's values are missing or not num_values long. Called
// during the load, or holding the HDF5 lock.
static bool vlx_rsp_locate_solutions(int64_t* offsets, vlx_raw_t* out_raw, hid_t rsp, size_t num_states, size_t num_values, bool per_state) {
	vlx_raw_t raw = VLX_RAW_NONE;
	bool all_raw = true;
	if (per_state) {
		char name[32];
		for (size_t s = 0; s < num_states; ++s) {
			md_snprintf(name, sizeof(name), "S%zu", s + 1);
			size_t dim = 0;
			if (!h5_link_exists(rsp, name) || h5_read_dataset_dims(&dim, 1, rsp, name) < 1 || dim != num_values) {
				MD_LOG_ERROR("Response eigenvector '%s' is missing or does not hold %zu values", name, num_values);
				return false;
			}
			hid_t dset = H5Dopen(rsp, name, H5P_DEFAULT);
			int64_t off = -1;
			const vlx_raw_t r = dset != H5I_INVALID_HID ? vlx_h5_raw_location(&off, dset) : VLX_RAW_NONE;
			if (dset != H5I_INVALID_HID) H5Dclose(dset);
			if (r == VLX_RAW_NONE || (s > 0 && r != raw)) all_raw = false;
			raw = r;
			offsets[s] = off;
		}
	} else {
		size_t dims[2] = { 0 };
		if (h5_read_dataset_dims(dims, 2, rsp, "full_solutions_matrix") != 2 || dims[0] < num_states || dims[1] != num_values) {
			MD_LOG_ERROR("Response eigenvectors 'full_solutions_matrix' do not hold %zu rows of %zu values", num_states, num_values);
			return false;
		}
		hid_t dset = H5Dopen(rsp, "full_solutions_matrix", H5P_DEFAULT);
		int64_t off = -1;
		raw = dset != H5I_INVALID_HID ? vlx_h5_raw_location(&off, dset) : VLX_RAW_NONE;
		if (dset != H5I_INVALID_HID) H5Dclose(dset);
		const size_t elem = (raw == VLX_RAW_F32LE || raw == VLX_RAW_F32BE) ? 4 : 8;
		all_raw = raw != VLX_RAW_NONE;
		for (size_t s = 0; s < num_states; ++s) {
			offsets[s] = all_raw ? off + (int64_t)(s * num_values * elem) : -1;
		}
	}
	if (!all_raw) {
		for (size_t s = 0; s < num_states; ++s) offsets[s] = -1;
		raw = VLX_RAW_NONE;
	}
	*out_raw = raw;
	return true;
}

static bool h5_read_rsp_data(vlx_t* vlx, hid_t handle) {
	md_system_t* sys = vlx->sys;

	h5_read_scalar(&vlx->rsp.number_of_frequencies, handle, H5T_NATIVE_HSIZE, "number_of_states");
	if (vlx->rsp.number_of_frequencies > 0) {
		// Standard Linear Response data
		vlx->rsp.type = VLX_RSP_LINEAR;

		if (h5_check_dataset_exists(handle, "num_core")) {
			h5_read_scalar(&vlx->rsp.num_core, handle, H5T_NATIVE_INT64, "num_core");
		}

		if (h5_check_dataset_exists(handle, "num_valence")) {
			h5_read_scalar(&vlx->rsp.num_valence, handle, H5T_NATIVE_INT64, "num_valence");
		}

		if (h5_check_dataset_exists(handle, "num_virtual")) {
			h5_read_scalar(&vlx->rsp.num_virtual, handle, H5T_NATIVE_INT64, "num_virtual");
		}

		// The excitation energies. What the frequency axis MEANS depends on the response type - these
		// for a linear response, a sampled grid for a complex polarisation propagator - which is why
		// it is one path filled from a different dataset per branch below.
		vlx_publish_h5_series(sys, handle, "eigenvalues", MD_STR_LIT("vlx/rsp/frequency"), MD_STR_LIT("Response Frequency"),
							  md_unit_hartree(), vlx->rsp.number_of_frequencies);

		// The response eigenvectors: their shape and where they are in the file, and NOT their values,
		// which are read state by state when something asks for them (vlx/rsp/solution_matrix). For a
		// large system they are most of the file - states x occupied x virtual x 2 doubles - and nothing
		// at load needs them.
		size_t num_values = 0, num_rows = 0;
		bool per_state = false;
		if (h5_check_dataset_exists(handle, "S1")) {
			h5_read_dataset_dims(&num_values, 1, handle, "S1");
			num_rows  = vlx->rsp.number_of_frequencies;
			per_state = true;
		} else if (h5_check_dataset_exists(handle, "full_solutions_matrix")) {
			size_t dims[2] = { 0 };
			h5_read_dataset_dims(dims, 2, handle, "full_solutions_matrix");
			num_rows   = dims[0];
			num_values = dims[1];
		}
		if (num_rows > 0 && num_values > 0) {
			int64_t* offsets = (int64_t*)md_alloc(vlx->arena, sizeof(int64_t) * num_rows);
			vlx_raw_t raw = VLX_RAW_NONE;
			if (!offsets || !vlx_rsp_locate_solutions(offsets, &raw, handle, num_rows, num_values, per_state)) {
				return false;
			}
			vlx->rsp.solution_matrix.size[0] = num_rows;
			vlx->rsp.solution_matrix.size[1] = num_values;
			vlx->rsp.solution_per_state = per_state;
			vlx->rsp.solution_offset    = offsets;
			vlx->rsp.solution_raw       = raw;
		}
	}

	// After the solution matrix is in hand, so its length is available to check a derived split
	// against, and after the SCF block was read - which vlx_read_h5_file guarantees.
	vlx_rsp_infer_occupied_virtual_split(vlx);

	// P and F for a RIXS run. Locals: nothing after this function needs them, because everything
	// they size is published here.
	size_t num_photons = 0;
	size_t num_final_states = 0;

	if (vlx->rsp.type == VLX_RSP_UNKNOWN) {
		// No standard response data, check for other types of response data by looking for type field
		if (h5_check_dataset_exists(handle, "rsp_type")) {
			char type_buf[32] = { 0 };
			h5_read_cstr(type_buf, sizeof(type_buf), handle, "rsp_type");
			if (strncmp(type_buf, "cpp", sizeof(type_buf)) == 0) {
				vlx->rsp.type = VLX_RSP_CPP;
			} else if (strncmp(type_buf, "c6", sizeof(type_buf)) == 0) {
				vlx->rsp.type = VLX_RSP_C6;
			} else if (strncmp(type_buf, "tpa_transition", sizeof(type_buf)) == 0) {
				vlx->rsp.type = VLX_RSP_TPA_TRANSITION;
			} else if (strncmp(type_buf, "tpa", sizeof(type_buf)) == 0) {
				vlx->rsp.type = VLX_RSP_TPA;
			} else if (strncmp(type_buf, "rixs", sizeof(type_buf)) == 0) {
				vlx->rsp.type = VLX_RSP_RIXS;
			}
		}

		if (vlx->rsp.type == VLX_RSP_C6) {
			// A homomolecular C6 value in a.u., and the whole of what this kind of run produces.
			double c6 = 0.0;
			if (h5_check_dataset_exists(handle, "c6")) {
				if (!h5_read_dataset_data(&c6, 1, handle, H5T_NATIVE_DOUBLE, "c6")) {
					MD_LOG_ERROR("Could not read c6 dataset");
					return false;
				}
				md_qm_publish_scalar(sys, MD_STR_LIT("vlx/rsp/c6"), MD_STR_LIT("C6 Coefficient"), md_unit_none(), c6);
			}
		} else if (vlx->rsp.type == VLX_RSP_CPP || vlx->rsp.type == VLX_RSP_TPA) {
			size_t dim;
			if (h5_read_dataset_dims(&dim, 1, handle, "frequencies")) {
				vlx->rsp.number_of_frequencies = dim;
				if (!vlx_publish_h5_series(sys, handle, "frequencies", MD_STR_LIT("vlx/rsp/frequency"), MD_STR_LIT("Response Frequency"), md_unit_hartree(), dim)) {
					return false;
				}
			}
		} else if (vlx->rsp.type == VLX_RSP_TPA_TRANSITION) {
			size_t dim;
			if (h5_read_dataset_dims(&dim, 1, handle, "photon_energies")) {
				vlx->rsp.number_of_frequencies = dim;
				if (!vlx_publish_h5_series(sys, handle, "photon_energies", MD_STR_LIT("vlx/rsp/frequency"), MD_STR_LIT("Response Frequency"), md_unit_hartree(), dim)) {
					return false;
				}
			}
		} else if (vlx->rsp.type == VLX_RSP_RIXS) {
			// The core-excited states are the frequency axis for a RIXS run, and they are also the
			// XAS side panel's own axis - so the same values land on both paths.
			size_t dim;
			if (h5_read_dataset_dims(&dim, 1, handle, "core_eigenvalues")) {
				vlx->rsp.number_of_frequencies = dim;
				if (!vlx_publish_h5_series(sys, handle, "core_eigenvalues", MD_STR_LIT("vlx/rsp/frequency"), MD_STR_LIT("Response Frequency"), md_unit_hartree(), dim)) {
					return false;
				}
				vlx_publish_h5_series(sys, handle, "core_eigenvalues", MD_STR_LIT("vlx/rsp/rixs/core_energy"), MD_STR_LIT("Core Energy"), md_unit_hartree(), dim);
			}

			if (h5_read_dataset_dims(&dim, 1, handle, "photon_energies")) {
				num_photons = dim;
			}
		}
	}

	// WHICH response calculation this was. Not derivable from the columns: a linear response and a
	// two-photon transition run both publish peaks over the same frequency axis, and telling them
	// apart by which optional sibling happens to be present is a guess that a file carrying partial
	// data gets wrong. The reader knows which it read; this is it saying so. Text rather than an
	// integer so nothing stored depends on this file's internal enum ordering.
	md_qm_publish_str(sys, MD_STR_LIT("vlx/rsp/type"), MD_STR_LIT("Response Type"), vlx_rsp_type_str(vlx->rsp.type));

	if (vlx->rsp.number_of_frequencies > 0) {
		const size_t num_freqs = vlx->rsp.number_of_frequencies;

		// Transition dipoles are STAGED, unlike everything else here. A dipole is published as a
		// group - a vector AND the origin it is drawn from - and the centre of charge that anchors
		// it cannot be computed until the whole file has been read. Half a group is not a dipole
		// anyone can draw, so they are published together in vlx_publish_whole_file_attributes.
		const size_t num_dipole_points = num_freqs * 3;
		if (h5_check_dataset_exists(handle, "electric_transition_dipoles")) {
			md_array_resize(vlx->rsp.electric_transition_dipoles, num_freqs, vlx->arena);
			md_memset(vlx->rsp.electric_transition_dipoles, 0, md_array_bytes(vlx->rsp.electric_transition_dipoles));
			if (!h5_read_dataset_data(vlx->rsp.electric_transition_dipoles, num_dipole_points, handle, H5T_NATIVE_DOUBLE, "electric_transition_dipoles")) {
				md_array_free(vlx->rsp.electric_transition_dipoles, vlx->arena);
				vlx->rsp.electric_transition_dipoles = NULL;
			}
		}

		if (h5_check_dataset_exists(handle, "magnetic_transition_dipoles")) {
			md_array_resize(vlx->rsp.magnetic_transition_dipoles, num_freqs, vlx->arena);
			md_memset(vlx->rsp.magnetic_transition_dipoles, 0, md_array_bytes(vlx->rsp.magnetic_transition_dipoles));
			if (!h5_read_dataset_data(vlx->rsp.magnetic_transition_dipoles, num_dipole_points, handle, H5T_NATIVE_DOUBLE, "magnetic_transition_dipoles")) {
				md_array_free(vlx->rsp.magnetic_transition_dipoles, vlx->arena);
				vlx->rsp.magnetic_transition_dipoles = NULL;
			}
		}

		if (h5_check_dataset_exists(handle, "velocity_transition_dipoles")) {
			md_array_resize(vlx->rsp.velocity_transition_dipoles, num_freqs, vlx->arena);
			md_memset(vlx->rsp.velocity_transition_dipoles, 0, md_array_bytes(vlx->rsp.velocity_transition_dipoles));
			if (!h5_read_dataset_data(vlx->rsp.velocity_transition_dipoles, num_dipole_points, handle, H5T_NATIVE_DOUBLE, "velocity_transition_dipoles")) {
				md_array_free(vlx->rsp.velocity_transition_dipoles, vlx->arena);
				vlx->rsp.velocity_transition_dipoles = NULL;
			}
		}

		// Two photon absorption, over the same frequency axis.
		vlx_publish_h5_series(sys, handle, "tpa_strengths/circular", MD_STR_LIT("vlx/rsp/tpa/circular"), MD_STR_LIT("Circular Polarisation"), md_unit_none(), num_freqs);
		vlx_publish_h5_series(sys, handle, "tpa_strengths/linear",   MD_STR_LIT("vlx/rsp/tpa/linear"),   MD_STR_LIT("Linear Polarisation"),   md_unit_none(), num_freqs);

		if (vlx->rsp.type == VLX_RSP_RIXS) {
			// RIXS involves three independent dimensions:
			//   C = number of core-excited (intermediate) states  -> rsp.number_of_frequencies
			//   F = number of final (valence-excited) states       -> num_final_states
			//   P = number of incoming photon energies            -> num_photons
			// The core states are summed over coherently inside the scattering amplitude and never
			// appear as an output dimension, so F is completely unrelated to C. The 2D datasets are
			// stored row-major as [F][P]. Derive F from a representative dataset rather than assuming.
			static const char* rixs_2d_fields[] = { "cross_sections", "energy_losses", "emission_energies" };
			for (size_t i = 0; i < MD_COUNTOF(rixs_2d_fields); ++i) {
				size_t dim[2] = { 0 };
				if (h5_read_dataset_dims(dim, (int)MD_COUNTOF(dim), handle, rixs_2d_fields[i]) == 2 && dim[0] > 0 && dim[1] > 0) {
					num_final_states = dim[0];

					if (num_photons == 0) {
						// 'photon_energies' was missing or unreadable, recover P from the column count.
						num_photons = dim[1];
					} else if (dim[1] != num_photons) {
						MD_LOG_ERROR("RIXS: dataset '%s' has %i columns, expected %i incoming photon energies",
							rixs_2d_fields[i], (int)dim[1], (int)num_photons);
						num_final_states = 0;
					}
					break;
				}
			}

			vlx_publish_h5_matrix(sys, handle, "cross_sections",    MD_STR_LIT("vlx/rsp/rixs/cross_section"),    MD_STR_LIT("Cross Section"),    md_unit_none(),     num_final_states, num_photons);
			vlx_publish_h5_matrix(sys, handle, "emission_energies", MD_STR_LIT("vlx/rsp/rixs/emission_energy"), MD_STR_LIT("Emission Energy"), md_unit_hartree(), num_final_states, num_photons);
			vlx_publish_h5_matrix(sys, handle, "energy_losses",     MD_STR_LIT("vlx/rsp/rixs/energy_loss"),     MD_STR_LIT("Energy Loss"),     md_unit_hartree(), num_final_states, num_photons);

			vlx_publish_h5_series(sys, handle, "core_osc_strengths",     MD_STR_LIT("vlx/rsp/rixs/core_oscillator_strength"), MD_STR_LIT("Core Oscillator Strength"), md_unit_none(), num_freqs);
			vlx_publish_h5_series(sys, handle, "elastic_cross_sections", MD_STR_LIT("vlx/rsp/rixs/elastic_cross_section"),    MD_STR_LIT("Elastic Cross Section"),    md_unit_none(), num_photons);
			vlx_publish_h5_series(sys, handle, "photon_energies",        MD_STR_LIT("vlx/rsp/rixs/photon_energy"),            MD_STR_LIT("Photon Energy"),           md_unit_hartree(), num_photons);

			if (num_freqs > 0) {
				vlx_publish_h5_scalar(sys, handle, "gamma_fwhm_ev", MD_STR_LIT("vlx/rsp/rixs/gamma_fwhm"), MD_STR_LIT("Core-hole Lifetime Broadening"), md_unit_electronvolt());
			}

			if (h5_check_dataset_exists(handle, "scattering_amplitudes")) {
				// Complex, shaped [F][P][3][3]: the Cartesian scattering amplitude tensor per final
				// state and photon energy. Published as two real attributes rather than one
				// interleaved buffer, because a value has one type and a consumer wanting the
				// modulus should not have to know the storage convention to get it.
				// Derive the element count from the dataset itself rather than assuming a rank.
				size_t dim[4] = {0};
				int ndim = h5_read_dataset_dims(dim, (int)MD_COUNTOF(dim), handle, "scattering_amplitudes");

				// h5_read_dataset_dims reports the rank of the dataset, which may exceed the number of
				// entries it actually wrote, so clamp before iterating.
				if (ndim > (int)MD_COUNTOF(dim)) {
					MD_LOG_ERROR("Unexpected rank of H5 dataset 'scattering_amplitudes'");
					ndim = 0;
				}

				size_t num_elem = (ndim > 0) ? 1 : 0;
				for (int i = 0; i < ndim; ++i) {
					num_elem *= dim[i];
				}

				// Sanity check against the dimensions derived above: [F][P][3][3] == F * P * 9.
				const size_t num_2d_elem = num_final_states * num_photons;
				if (num_elem > 0 && num_2d_elem > 0 && num_elem != num_2d_elem * 9) {
					MD_LOG_ERROR("RIXS: 'scattering_amplitudes' holds %i elements, expected %i (%i final states x %i photon energies x 3 x 3)",
						(int)num_elem, (int)(num_2d_elem * 9), (int)num_final_states, (int)num_photons);
				}

				if (num_elem > 0 && ndim == 4) {
					md_attribute_format_t format = {
						.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 4,
						.shape = { (uint32_t)dim[0], (uint32_t)dim[1], (uint32_t)dim[2], (uint32_t)dim[3] },
					};
					md_attribute_id_t re_id = md_qm_publish(sys, MD_STR_LIT("vlx/rsp/rixs/scattering_amplitude_re"), MD_STR_LIT("Scattering Amplitude (Re)"), md_unit_none(), format, NULL, 0);
					md_attribute_id_t im_id = md_qm_publish(sys, MD_STR_LIT("vlx/rsp/rixs/scattering_amplitude_im"), MD_STR_LIT("Scattering Amplitude (Im)"), md_unit_none(), format, NULL, 0);
					double* re = re_id != MD_ATTRIBUTE_INVALID ? (double*)md_attributes_data(&sys->attributes, re_id, MD_ATTRIBUTE_TYPE_F64) : NULL;
					double* im = im_id != MD_ATTRIBUTE_INVALID ? (double*)md_attributes_data(&sys->attributes, im_id, MD_ATTRIBUTE_TYPE_F64) : NULL;

					// Splits the interleaved complex data on disk into the two attributes.
					if (!re || !im || !h5_read_complex_dataset_split(re, im, num_elem, handle, "scattering_amplitudes")) {
						if (re_id != MD_ATTRIBUTE_INVALID) md_attributes_remove(&sys->attributes, re_id);
						if (im_id != MD_ATTRIBUTE_INVALID) md_attributes_remove(&sys->attributes, im_id);
					}
				}
			}
		} else {
			vlx_publish_h5_series(sys, handle, "cross_sections", MD_STR_LIT("vlx/rsp/tpa/cross_section"), MD_STR_LIT("Cross Section"), md_unit_none(), num_freqs);
		}

		// The complex polarisation propagator outputs, sampled over the same frequency axis.
		vlx_publish_h5_series(sys, handle, "sigma",            MD_STR_LIT("vlx/rsp/cpp/sigma"),            MD_STR_LIT("Absorption Cross Section"), md_unit_none(), num_freqs);
		vlx_publish_h5_series(sys, handle, "optical-rotation", MD_STR_LIT("vlx/rsp/cpp/optical_rotation"), MD_STR_LIT("Optical Rotation"),         md_unit_none(), num_freqs);
		vlx_publish_h5_series(sys, handle, "delta-epsilon",    MD_STR_LIT("vlx/rsp/cpp/delta_epsilon"),    MD_STR_LIT(u8"Δε"),                     md_unit_none(), num_freqs);

		// One value per EXCITED STATE, which only a linear response has: the other response types
		// sample a frequency grid rather than resolving states, so a peak list read from one of them
		// would be indexed by something it does not have.
		if (vlx->rsp.type == VLX_RSP_LINEAR) {
			vlx_publish_h5_series(sys, handle, "oscillator_strengths", MD_STR_LIT("vlx/rsp/oscillator_strength"), MD_STR_LIT("Oscillator Strength"), md_unit_none(), num_freqs);
			vlx_publish_h5_series(sys, handle, "rotatory_strengths",   MD_STR_LIT("vlx/rsp/rotatory_strength"),   MD_STR_LIT("Rotatory Strength"),   md_unit_none(), num_freqs);
		}
	}

	return true;
}

static bool h5_read_vib_data(vlx_t* vlx, hid_t handle) {
	size_t number_of_modes = 0;

	// Attempt to read number_of_modes (Available in new format)
	if (!h5_read_scalar(&number_of_modes, handle, H5T_NATIVE_HSIZE, "number_of_modes")) {
		// Fallback (Old format, read force_constant dims to get number of modes)
		size_t dim[2];
		int num_dim = h5_read_dataset_dims(dim, 2, handle, "force_constants");
		if (num_dim <= 0) {
			return false;
		}
		// This is a fix because the input data in one version is supplied as a 2D object
		number_of_modes = (num_dim == 1) ? dim[0] : dim[1];
	}

	if (number_of_modes == 0) {
		return false;
	}

	md_system_t* sys = vlx->sys;

	// Read straight into the attribute table. There is nothing a later step has to look at here -
	// a vibrational spectrum is not indexed by anything the AO pipeline touches - so nothing is
	// staged and the reader IS the publisher.
	if (h5_check_dataset_exists(handle, "force_constants") &&
		!vlx_publish_h5_series(sys, handle, "force_constants", MD_STR_LIT("vlx/vib/force_constant"), MD_STR_LIT("Force Constant"), md_unit_none(), number_of_modes)) {
		return false;
	}

	if (h5_check_dataset_exists(handle, "ir_intensities") &&
		!vlx_publish_h5_series(sys, handle, "ir_intensities", MD_STR_LIT("vlx/vib/ir_intensity"), MD_STR_LIT("IR Intensity"), md_qm_unit_km_per_mol(), number_of_modes)) {
		return false;
	}

	if (h5_check_dataset_exists(handle, "vib_frequencies") &&
		!vlx_publish_h5_series(sys, handle, "vib_frequencies", MD_STR_LIT("vlx/vib/frequency"), MD_STR_LIT("Frequency"), md_qm_unit_wavenumber(), number_of_modes)) {
		return false;
	}

	if (h5_check_dataset_exists(handle, "reduced_masses") &&
		!vlx_publish_h5_series(sys, handle, "reduced_masses", MD_STR_LIT("vlx/vib/reduced_mass"), MD_STR_LIT("Reduced Mass"), md_qm_unit_amu(), number_of_modes)) {
		return false;
	}

	// The displacements, {M,N} of 3 component values: the mode axis leads so one mode's
	// displacements are contiguous, which is the case the ATTRIBUTES note in md_system.h uses as its
	// example of why an atom axis is not always shape[0].
	//
	// Two layouts in the wild - one [M][N][3] dataset, or a group of per mode datasets - and both
	// are read into the same reserved storage, one plane at a time in the group case.
	if (vlx->number_of_atoms == 0) {
		MD_LOG_ERROR("Missing number of atoms, is required for normal modes");
		return false;
	}

	hid_t obj_info = H5Oopen(handle, "normal_modes", H5P_DEFAULT);
	if (obj_info == H5I_INVALID_HID) {
		MD_LOG_ERROR("Failed to open 'normal_modes' object");
		return false;
	}

	const size_t mode_len = vlx->number_of_atoms * 3;
	md_attribute_format_t mode_format = {
		.type = MD_ATTRIBUTE_TYPE_F64, .components = 3, .rank = 2,
		.shape = { (uint32_t)number_of_modes, (uint32_t)vlx->number_of_atoms },
	};

	H5I_type_t obj_type = H5Iget_type(obj_info);
	if (obj_type == H5I_GROUP) {
		hid_t normal_modes_id = H5Gopen(handle, "normal_modes", H5P_DEFAULT);
		if (normal_modes_id != H5I_INVALID_HID) {
			md_attribute_id_t id = md_qm_publish(sys, MD_STR_LIT("qm/atom/normal_mode"), MD_STR_LIT("Normal Mode"), md_unit_none(), mode_format, NULL, 0);
			double* dst = id != MD_ATTRIBUTE_INVALID ? (double*)md_attributes_data(&sys->attributes, id, MD_ATTRIBUTE_TYPE_F64) : NULL;
			if (!dst) {
				if (id != MD_ATTRIBUTE_INVALID) md_attributes_remove(&sys->attributes, id);
				H5Gclose(normal_modes_id);
				H5Oclose(obj_info);
				return false;
			}

			char lbl[32];
			for (size_t i = 0; i < number_of_modes; ++i) {
				md_snprintf(lbl, sizeof(lbl), "%zu", i + 1);
				if (!h5_read_dataset_data(dst + i * mode_len, mode_len, normal_modes_id, H5T_NATIVE_DOUBLE, lbl)) {
					MD_LOG_ERROR("Failed to extract dataset in '%s' normal mode", lbl);
					md_attributes_remove(&sys->attributes, id);
					H5Gclose(normal_modes_id);
					H5Oclose(obj_info);
					return false;
				}
			}
			H5Gclose(normal_modes_id);
		}
	} else if (obj_type == H5I_DATASET) {
		size_t data_dim[3];
		int num_dim = h5_read_dataset_dims(data_dim, 3, handle, "normal_modes");

		if (num_dim != 3 || data_dim[0] != number_of_modes || data_dim[1] != vlx->number_of_atoms || data_dim[2] != 3) {
			MD_LOG_ERROR("Unexpected dimensions in normal_modes dataset");
			H5Oclose(obj_info);
			return false;
		}

		if (!vlx_publish_h5(sys, handle, "normal_modes", MD_STR_LIT("qm/atom/normal_mode"), MD_STR_LIT("Normal Mode"), md_unit_none(), mode_format)) {
			MD_LOG_ERROR("Failed to read normal_modes dataset");
			H5Oclose(obj_info);
			return false;
		}
	} else {
		MD_LOG_ERROR("Unrecognized object type for 'normal_modes'");
		H5Oclose(obj_info);
		return false;
	}
	H5Oclose(obj_info);

	size_t number_of_external_frequencies = 0;
	if (h5_read_scalar(&number_of_external_frequencies, handle, H5T_NATIVE_HSIZE, "number_of_external_frequencies")) {
		if (h5_check_dataset_exists(handle, "external_frequencies") &&
			!vlx_publish_h5_series(sys, handle, "external_frequencies", MD_STR_LIT("vlx/vib/external_frequency"), MD_STR_LIT("External Frequency"), md_unit_hartree(), number_of_external_frequencies)) {
			return false;
		}

		// {E,M}: one row of per mode activities per external frequency, exactly how the dataset is
		// stored. The external frequency axis leads for the same reason the mode axis leads the
		// displacements - one row is contiguous, so a consumer plotting the spectrum at one
		// frequency hands a plotting library a pointer rather than a stride.
		if (h5_check_dataset_exists(handle, "raman_activities") &&
			!vlx_publish_h5_matrix(sys, handle, "raman_activities", MD_STR_LIT("vlx/vib/raman_activity"), MD_STR_LIT("Raman Activity"), md_unit_none(), number_of_external_frequencies, number_of_modes)) {
			return false;
		}
	}

	return true;
}

// This procedure is an abstraction to help read illformed groups containing a collection of individual datasets containing one value each.
// The expected names of the datasets are '0', '1', ... up to the expected count. The dataset prefix is used for error messages only, it does not have to be present in the actual dataset names.
static bool h5_extract_group_as_array_double(md_array(double)* out_data, hid_t group_handle, md_allocator_i* arena) {
	MD_ASSERT(out_data);
	MD_ASSERT(arena);

	hsize_t num_links = 0;
	if (H5Gget_num_objs(group_handle, &num_links) < 0) {
		MD_LOG_ERROR("Failed to get number of links in group");
		return false;
	}

	size_t expected_count = (size_t)num_links;
	md_array_ensure(*out_data, expected_count, arena);

	for (size_t i = 0; i < expected_count; ++i) {
		char dataset_name[64];
		md_snprintf(dataset_name, sizeof(dataset_name), "%zu", i);
		if (!h5_check_dataset_exists(group_handle, dataset_name)) {
			MD_LOG_ERROR("Expected dataset '%s' in group not found", dataset_name);
			return false;
		}

		double value;
		if (!h5_read_dataset_data(&value, 1, group_handle, H5T_NATIVE_DOUBLE, dataset_name)) {
			MD_LOG_ERROR("Failed to read dataset '%s' in group", dataset_name);
			return false;
		}
		md_array_push_no_grow(*out_data, value);
	}
	return true;
}

static bool h5_extract_as_array_double(md_array(double)* out_data, hid_t handle, const char* name, md_allocator_i* arena) {
	MD_ASSERT(out_data);
	MD_ASSERT(name);
	MD_ASSERT(arena);

	bool result = false;
	
	H5I_type_t obj_type = h5_get_object_type(handle, name);
	if (obj_type == H5I_GROUP) {
		hid_t obj_handle = H5Oopen(handle, name, H5P_DEFAULT);
		if (obj_handle < 0) {
			MD_LOG_ERROR("Failed to open object '%s'", name);
			return false;
		}
		result = h5_extract_group_as_array_double(out_data, obj_handle, arena);
		H5Oclose(obj_handle);
	} else if (obj_type == H5I_DATASET) {
		size_t dim;
		int num_dim = h5_read_dataset_dims(&dim, 1, handle, name);
		if (num_dim <= 0) {
			MD_LOG_ERROR("Invalid dimensions in dataset '%s'", name);
			goto done;
		}
		md_array_resize(*out_data, dim, arena);
		md_memset(*out_data, 0, md_array_bytes(*out_data));
		result = h5_read_dataset_data(*out_data, dim, handle, H5T_NATIVE_DOUBLE, name);
	} else {
		MD_LOG_ERROR("Unrecognized object type for '%s'", name);
	}

done:
	return result;
}

static bool h5_read_opt_data(vlx_t* vlx, hid_t handle) {
	const vlx_opt_type_t opt_types[] = { VLX_OPT_GEOMETRY, VLX_OPT_CONSTRAINED, VLX_OPT_IRC };
	const char* valid_prefixes[] = { "opt", "scan", "irc" };
	const char* energy_ident = NULL;
	const char* coord_ident = NULL;
	H5I_type_t  coord_type = H5I_BADID;
    vlx_opt_type_t opt_type = VLX_OPT_UNKNOWN;

	for (size_t i = 0; i < MD_COUNTOF(valid_prefixes); ++i) {
		H5I_type_t type = -1;
		char energy_name[32];
		char coord_name[32];

		md_snprintf(energy_name, sizeof(energy_name), "%s_energies", valid_prefixes[i]);
		md_snprintf(coord_name, sizeof(coord_name), "%s_coordinates_au", valid_prefixes[i]);

		type = h5_get_object_type(handle, coord_name);
		if (type == H5I_DATASET || type == H5I_GROUP) {
			coord_ident = coord_name;
			coord_type = type;
		}

		type = h5_get_object_type(handle, energy_name);
		if (type == H5I_DATASET || type == H5I_GROUP) {
			energy_ident = energy_name;
			opt_type = opt_types[i];
			break;
		}
	}

	if (energy_ident) {
		md_system_t* sys = vlx->sys;

		// The energies come as either one dataset or a group of one value datasets, so they are
		// gathered locally first - the only thing here that cannot be read straight into the table.
		md_array(double) energies = 0;
		if (!h5_extract_as_array_double(&energies, handle, energy_ident, vlx->arena)) {
			return false;
		}

		const size_t len = md_array_size(energies);
		if (len == 0) {
			return false;
		}

		md_attribute_format_t energy_format = {
			.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = { (uint32_t)len },
		};
		md_qm_publish(sys, MD_STR_LIT("vlx/opt/energy"), MD_STR_LIT("Energy"), md_unit_hartree(), energy_format, energies, len * sizeof(double));
		md_array_free(energies, vlx->arena);

		// WHICH optimisation. A geometry optimisation and an IRC scan are the same energy-per-step
		// column, and only the reader knows that the middle of one of them is a transition state
		// rather than a step on the way down.
		md_qm_publish_str(sys, MD_STR_LIT("vlx/opt/type"), MD_STR_LIT("Optimization Type"), vlx_opt_type_str(opt_type));

		// WHICH electronic state was optimised - 0 is the ground state. Only a geometry optimisation
		// has one; a transition state search or an IRC scan walks a path rather than relaxing a
		// state, and publishing 0 for those would name a state they never chose.
		size_t state_index = 0;
		if (h5_check_dataset_exists(handle, "state_index") && !h5_read_scalar(&state_index, handle, H5T_NATIVE_INT64, "state_index")) {
			return false;
		}
		if (opt_type == VLX_OPT_GEOMETRY) {
			// 0 when the file does not name one, which is the ground state - the state a geometry
			// optimisation relaxes unless it says otherwise.
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/opt/state_index"), MD_STR_LIT("Optimized State"), md_unit_none(), (double)state_index);
		}

		// Only for an IRC, where it names the step the path was walked out from in both directions -
		// the energy every other step is measured against. Any other run has no such step, and
		// publishing 0 there would name one.
		size_t ts_index = 0;
		if (h5_check_dataset_exists(handle, "ts_index") && !h5_read_scalar(&ts_index, handle, H5T_NATIVE_INT64, "ts_index")) {
			return false;
		}
		if (opt_type == VLX_OPT_IRC) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/opt/irc_ts_index"), MD_STR_LIT("Transition State Step"), md_unit_none(), (double)ts_index);
		}

		if (coord_ident && coord_type == H5I_DATASET) {
			size_t dim[4];
			int num_dim = h5_read_dataset_dims(dim, MD_COUNTOF(dim), handle, coord_ident);
			if (num_dim <= 0) {
				MD_LOG_ERROR("Invalid dimensions in '%s'", coord_ident);
				return false;
			}

			if (dim[1] != vlx->number_of_atoms || dim[2] != 3) {
				MD_LOG_ERROR("Unexpected dimensions in '%s'", coord_ident);
				return false;
			}

			if (dim[0] != len) {
				MD_LOG_ERROR("Energy/coordinate step count mismatch between '%s' and '%s'", energy_ident, coord_ident);
				return false;
			}

			// {P,N} of 3 component values, read straight into the table and converted to Angstrom in
			// place - the same unit the system's own coordinates are in, so a consumer comparing a
			// step against the loaded geometry does not have to convert first.
			md_attribute_format_t coord_format = {
				.type = MD_ATTRIBUTE_TYPE_F64, .components = 3, .rank = 2,
				.shape = { (uint32_t)dim[0], (uint32_t)dim[1] },
			};
			if (!vlx_publish_h5(sys, handle, coord_ident, MD_STR_LIT("vlx/opt/coordinate"), MD_STR_LIT("Coordinate"), md_unit_angstrom(), coord_format)) {
				return false;
			}

			const md_attribute_t* attr = md_attributes_find(&sys->attributes, MD_STR_LIT("vlx/opt/coordinate"));
			double* coord = attr ? (double*)md_attributes_data(&sys->attributes, attr->id, MD_ATTRIBUTE_TYPE_F64) : NULL;
			if (coord) {
				for (size_t i = 0; i < dim[0] * dim[1] * 3; ++i) {
					coord[i] *= BOHR_TO_ANGSTROM;
				}
			}
		}

		return true;
	}

	return false;
}

static bool h5_read_core_data(vlx_t* vlx, hid_t handle) {
	MD_ASSERT(vlx);

	if (!h5_read_str(&vlx->basis_set_ident, handle, "basis_set", vlx->arena)) {
		return false;
	}

	if (!h5_read_str(&vlx->dft_func_label, handle, "dft_func_label", vlx->arena)) {
		return false;
	}

	if (!h5_read_scalar(&vlx->molecular_charge, handle, H5T_NATIVE_DOUBLE, "molecular_charge")) {
		return false;
	}

	if (!h5_read_scalar(&vlx->nuclear_repulsion_energy, handle, H5T_NATIVE_DOUBLE, "nuclear_repulsion")) {
		return false;
	}

	if (!h5_read_scalar(&vlx->number_of_alpha_electrons, handle, H5T_NATIVE_INT64, "number_of_alpha_electrons")) {
		return false;
	}

	if (!h5_read_scalar(&vlx->number_of_atoms, handle, H5T_NATIVE_INT64, "number_of_atoms")) {
		return false;
	}

	if (!h5_read_scalar(&vlx->number_of_beta_electrons, handle, H5T_NATIVE_INT64, "number_of_beta_electrons")) {
		return false;
	}

	if (!h5_read_str(&vlx->potfile_text, handle, "potfile_text", vlx->arena)) {
		return false;
	}

	if (!h5_read_scalar(&vlx->spin_multiplicity, handle, H5T_NATIVE_INT64, "spin_multiplicity")) {
		return false;
	}

	if (vlx->number_of_atoms == 0) {
		MD_LOG_ERROR("Number of atoms is zero");
		return false;
	}

	md_array_resize(vlx->atom_coordinates, vlx->number_of_atoms, vlx->arena);
	md_memset(vlx->atom_coordinates, 0, md_array_bytes(vlx->atom_coordinates));
	if (!h5_read_dataset_data(vlx->atom_coordinates, md_array_size(vlx->atom_coordinates) * 3, handle, H5T_NATIVE_DOUBLE, "atom_coordinates")) {
		return false;
	}

	md_array_resize(vlx->atomic_numbers, vlx->number_of_atoms, vlx->arena);
	md_memset(vlx->atomic_numbers, 0, md_array_bytes(vlx->atomic_numbers));
	if (!h5_read_dataset_data(vlx->atomic_numbers, md_array_size(vlx->atomic_numbers), handle, H5T_NATIVE_UINT8, "nuclear_charges")) {
		return false;
	}

	// Convert Atomic units to Ångström
	if (vlx->atom_coordinates) {
		for (size_t i = 0; i < vlx->number_of_atoms; ++i) {
			vlx->atom_coordinates[i].x *= BOHR_TO_ANGSTROM;
			vlx->atom_coordinates[i].y *= BOHR_TO_ANGSTROM;
			vlx->atom_coordinates[i].z *= BOHR_TO_ANGSTROM;
		}
	}

	if (h5_check_dataset_exists(handle, "qm_atom_indices")) {
        md_array_resize(vlx->local_to_global_atom_idx, vlx->number_of_atoms, vlx->arena);
		if (!h5_read_dataset_data(vlx->local_to_global_atom_idx, vlx->number_of_atoms, handle, H5T_NATIVE_INT32, "qm_atom_indices")) {
			return false;
		}
	}

	return true;
}

// AN EXCITED STATE'S DENSITIES AS FACTORS, never as matrices.
//
// With t = X - Y the state's (occupied x virtual) amplitudes and C the MO coefficients (rows), the attachment density
// is C_v^T (t^T t) C_v and the detachment density C_o^T (t t^T) C_o. Each is published as a set of factors f_k with
// weights w_k, D = sum_k w_k f_k f_k^T (md_qm_density_factors), which is what the tiles (md_gto_dmat_build) and the
// isosurface fields (md_gto_iso_field_create_products) are made of: exact, and nothing A x A is formed.
//
//   attachment: B = t C_v, one factor per occupied orbital (B^T B = C_v^T t^T t C_v): nocc * nvir * A.
//   detachment: a pivoted Cholesky of M = t t^T (occupied x occupied, positive semidefinite), M = L L^T to round off,
//               its rank r factors sum_i L_ik c_i: nocc^2 nvir / 2 for M, nocc^2 r for L, r * nocc * A for the factors.
//   difference: attachment minus detachment, both sets, the detachment's weights negated.

// t = X - Y from one state's row of the response solutions {vec_len}: amp {nocc, nvir}. False for a row of neither
// nocc * nvir (X) nor twice that (X and Y).
static bool vlx_state_amplitudes(double* amp, const double* solution_vector, size_t vec_len, size_t nocc, size_t nvir) {
	const size_t n = nocc * nvir;
	if (vec_len == n) {
		md_memcpy(amp, solution_vector, sizeof(double) * n);
	} else if (vec_len == 2 * n) {
		for (size_t k = 0; k < n; ++k) amp[k] = solution_vector[k] - solution_vector[n + k];
	} else {
		MD_LOG_ERROR("Response solution vector holds %zu values, expected %zu or %zu (%zu occupied x %zu virtual)", vec_len, n, 2 * n, nocc, nvir);
		return false;
	}
	return true;
}

// The attachment density's factors: out {nocc, A}, row i = sum_a t_ia c_(nocc + a)
static void vlx_attachment_factors(double* out, const double* amp, size_t nocc, size_t nvir, const double* coeff, size_t num_ao) {
	md_memset(out, 0, sizeof(double) * nocc * num_ao);
	for (size_t i = 0; i < nocc; ++i) {
		double* row = out + i * num_ao;
		for (size_t a = 0; a < nvir; ++a) {
			const double t = amp[i * nvir + a];
			if (t == 0.0) continue;
			const double* c = coeff + (nocc + a) * num_ao;
			for (size_t mu = 0; mu < num_ao; ++mu) row[mu] += t * c[mu];
		}
	}
}

// The detachment density's factors: out {nocc, A}, rows past the rank zero. Returns the rank: the pivots of M's
// Cholesky above 1e-14 of its largest diagonal (what is left is below round off of M itself).
static size_t vlx_detachment_factors(double* out, const double* amp, size_t nocc, size_t nvir, const double* coeff, size_t num_ao) {
	md_memset(out, 0, sizeof(double) * nocc * num_ao);
	md_temp_scope_t temp = md_temp_begin();
	double* M = md_temp_alloc_array(temp, double, nocc * nocc);    // M = t t^T
	double* L = md_temp_alloc_array(temp, double, nocc * nocc);    // column k at [k * nocc]
	double* d = md_temp_alloc_array(temp, double, nocc);           // what is left of M's diagonal
	uint8_t* used = md_temp_alloc_array(temp, uint8_t, nocc);
	size_t r = 0;
	if (M && L && d && used) {
		for (size_t i = 0; i < nocc; ++i) {
			const double* ti = amp + i * nvir;
			for (size_t j = i; j < nocc; ++j) {
				const double* tj = amp + j * nvir;
				double v = 0.0;
				for (size_t a = 0; a < nvir; ++a) v += ti[a] * tj[a];
				M[i * nocc + j] = v;
				M[j * nocc + i] = v;
			}
		}
		double dmax = 0.0;
		for (size_t i = 0; i < nocc; ++i) {
			d[i] = M[i * nocc + i];
			used[i] = 0;
			dmax = MD_MAX(dmax, d[i]);
		}
		const double tol = 1.0e-14 * dmax;
		for (r = 0; r < nocc; ++r) {
			size_t p = nocc;
			double best = tol;
			for (size_t i = 0; i < nocc; ++i) {
				if (!used[i] && d[i] > best) { best = d[i]; p = i; }
			}
			if (p == nocc) break;
			used[p] = 1;
			double* Lk = L + r * nocc;
			const double lpp = sqrt(d[p]);
			for (size_t i = 0; i < nocc; ++i) {
				if (used[i] && i != p) { Lk[i] = 0.0; continue; }
				double v = M[i * nocc + p];
				for (size_t k = 0; k < r; ++k) v -= L[k * nocc + i] * L[k * nocc + p];
				Lk[i] = i == p ? lpp : v / lpp;
			}
			for (size_t i = 0; i < nocc; ++i) {
				if (!used[i]) d[i] -= Lk[i] * Lk[i];
			}
			d[p] = 0.0;
		}
		// the factors: row k = sum_i L_ik c_i
		for (size_t k = 0; k < r; ++k) {
			double* row = out + k * num_ao;
			const double* Lk = L + k * nocc;
			for (size_t i = 0; i < nocc; ++i) {
				if (Lk[i] == 0.0) continue;
				const double* c = coeff + i * num_ao;
				for (size_t mu = 0; mu < num_ao; ++mu) row[mu] += Lk[i] * c[mu];
			}
		}
	}
	md_temp_end(temp);
	return r;
}

static double vlx_dot(const double* a, const double* b, size_t count) {
	double sum = 0.0;
	for (size_t i = 0; i < count; ++i) {
		sum += a[i] * b[i];
	}
	return sum;
}

static double vlx_normalize(double* vec, size_t count) {
	double norm = sqrt(vlx_dot(vec, vec, count));
	if (norm > 0.0) {
		const double inv_norm = 1.0 / norm;
		for (size_t i = 0; i < count; ++i) {
			vec[i] *= inv_norm;
		}
	}
	return norm;
}

// ---------------------------------------------------------------------------
// POLARIZABLE EMBEDDING ENVIRONMENT
//
// A run with polarizable embedding names its potential file in the SCF settings (scf/potfile) - as
// the path it was GIVEN, relative to wherever VeloxChem ran or absolute on that machine. The file
// itself is not in the .h5. potfile_text at the root holds whatever pe_options['potfile'] pointed at
// when the results were written, which for a while has been the PyFraME JSON VeloxChem converted the
// .pot into (pe_sanity_check -> write_pe_jsonfile). That JSON layout is not current, and is not read:
// the .pot is, from disk beside the .h5, and a .h5 opened without it is the same calculation minus
// its context - the environment is left out and the load goes on.
// ---------------------------------------------------------------------------

// The induced dipoles the embedding converged to, scf/embedding_induced_dipoles: [P][3], atomic units
// (e bohr), written by VeloxChem's fika embedding (SCFDriver, FikaEmbeddingSCF.get_induced_dipoles).
// P runs over the POLARIZABLE sites only (vlx_mm_site_polarizable), in fika's order: its potfile
// reader adds the fragments in the order the file first lists them, fika::polarizable_sites walks
// the polarizable ones in that order and a fragment's sites in file order. That is FILE ROW order -
// fika refuses a fragment whose rows are split - and NOT the order the sites become atoms in, which
// follows the fragment numbers (vlx_mm_order_sites). A reference run (pe_frame_000000.pot: 769
// sites, fragments 6, 8 and 9 polarizable, 48 sites) has 48 dipoles, whose sizes follow the
// polarizabilities site by site in that order.
#define VLX_H5_INDUCED_DIPOLES "embedding_induced_dipoles"

// How many the file holds; 0 when it holds none, or nothing shaped [P][3] (which the reader logs)
static size_t h5_induced_dipole_count(hid_t scf_handle) {
	if (!h5_link_exists(scf_handle, VLX_H5_INDUCED_DIPOLES)) {
		return 0;
	}
	size_t dim[2] = {0};
	const int rank = h5_read_dataset_dims(dim, 2, scf_handle, VLX_H5_INDUCED_DIPOLES);
	return (rank == 2 && dim[1] == 3) ? dim[0] : 0;
}

// The candidates, in order: the reference resolved against the .h5's folder (a run directory copied
// as a whole), the reference's file name in that folder (the .pot copied next to the .h5 - also
// VeloxChem's own fallback in pe_sanity_check), and an absolute reference as written (a local run).
static bool vlx_resolve_potfile(char* out_buf, size_t out_cap, md_str_t h5_filename, md_str_t ref) {
	const md_str_t folder = md_path_folder(h5_filename);	// Empty for a bare file name, which is the cwd
	const md_str_t name   = md_path_filename(ref);		// The whole reference when it names no folder

	const bool absolute = md_path_is_absolute(ref);

	char  bufs[2][2048];
	md_str_t candidates[3];
	size_t num_candidates = 0;
	if (!absolute) {
		md_snprintf(bufs[0], sizeof(bufs[0]), MD_STR_FMT MD_STR_FMT, MD_STR_ARG(folder), MD_STR_ARG(ref));
		candidates[num_candidates++] = md_str_from_cstr(bufs[0]);
	}
	if (absolute || name.len != ref.len) {
		md_snprintf(bufs[1], sizeof(bufs[1]), MD_STR_FMT MD_STR_FMT, MD_STR_ARG(folder), MD_STR_ARG(name));
		candidates[num_candidates++] = md_str_from_cstr(bufs[1]);
	}
	if (absolute) {
		candidates[num_candidates++] = ref;
	}

	for (size_t i = 0; i < num_candidates; ++i) {
		if (md_path_is_valid(candidates[i]) && !md_path_is_directory(candidates[i])) {
			md_str_copy_to_char_buf(out_buf, out_cap, candidates[i]);
			return true;
		}
	}
	return false;
}

typedef struct vlx_mm_frag_type_t {
	const char* name;				// Interned by md_pot, so the pointer is the identity
	md_array(uint32_t) charge_rows;
	md_array(uint32_t) polarizability_rows;
} vlx_mm_frag_type_t;

static vlx_mm_frag_type_t* vlx_mm_frag_type(md_array(vlx_mm_frag_type_t)* types, md_hashmap32_t* map, md_str_t name, md_allocator_i* alloc) {
	const uint64_t key = (uint64_t)(uintptr_t)name.ptr;
	const uint32_t* idx = md_hashmap_get(map, key);
	if (idx) {
		return *types + *idx;
	}
	vlx_mm_frag_type_t type = { .name = name.ptr };
	md_array_push(*types, type, alloc);
	md_hashmap_add(map, key, (uint32_t)(md_array_size(*types) - 1));
	return md_array_last(*types);
}

// Whether the embedding induces a dipole on a site, by fika's rule (FikaPotfileReader and
// fika::polarizable_sites): a fragment named '_npe' is not polarizable and one named '_pe' is,
// whatever the @polarizabilities section says; a name with neither tag is polarizable when its
// type has polarizabilities. Within a polarizable fragment a site of zero (isotropic) polarizability
// is no polarizable site either. Not what atom/polarizability says, which is the file's parameter.
static bool vlx_mm_site_polarizable(md_str_t fragment_name, bool type_has_polarizabilities, double isotropic) {
	bool polarizable = type_has_polarizabilities;
	if (md_str_ends_with(fragment_name, MD_STR_LIT("_npe"))) {
		polarizable = false;
	} else if (md_str_ends_with(fragment_name, MD_STR_LIT("_pe"))) {
		polarizable = true;
	}
	return polarizable && isotropic != 0.0;
}

// Expands the per fragment TYPE rows of @charges and @polarizabilities into one value per site, by
// the rule VeloxChem applies when it builds the embedding (write_pe_jsonfile): sites are grouped into
// fragments by their fragment NUMBER, a fragment is of the type named on its first site, and its k-th
// site takes the k-th row of that type. A type absent from a section contributes zero there - a type
// without polarizabilities is embedded non-polarizably, which is all that absence means.
//
// Anything VeloxChem would have refused (a site without a fragment, a type whose rows do not match the
// size of a fragment of it) means this is NOT the potential the calculation ran with, and then nothing
// of it is used: its sites would be a plausible environment that was never there.
static bool vlx_mm_resolve_parameters(vlx_mm_t* mm, md_allocator_i* alloc) {
	const md_pot_t* pot = &mm->pot;
	const size_t num_sites = pot->num_sites;

	md_temp_scope_t temp = md_temp_begin_avoid(alloc);
	md_allocator_i* temp_alloc = md_temp_allocator(temp);
	bool result = false;

	uint32_t* local_idx = md_temp_alloc_array(temp, uint32_t, num_sites);	// Index within its fragment
	uint32_t* first     = md_temp_alloc_array(temp, uint32_t, num_sites);	// The first site of its fragment
	md_hashmap32_t frag_first = { .allocator = temp_alloc };
	md_hashmap32_t frag_size  = { .allocator = temp_alloc };
	md_hashmap32_t type_map   = { .allocator = temp_alloc };
	md_array(vlx_mm_frag_type_t) types = 0;

	for (size_t i = 0; i < num_sites; ++i) {
		const md_pot_site_t* site = &pot->sites[i];
		if (site->fragment_id < 0 || md_str_empty(site->fragment_name)) {
			MD_LOG_ERROR("POT: site %zu has no fragment name and number, which a VeloxChem potential requires", i + 1);
			goto done;
		}
		const uint64_t key = (uint64_t)(uint32_t)site->fragment_id;
		uint32_t* size = md_hashmap_get(&frag_size, key);
		if (size) {
			local_idx[i] = (*size)++;
			first[i]     = *(const uint32_t*)md_hashmap_get(&frag_first, key);
		} else {
			local_idx[i] = 0;
			first[i]     = (uint32_t)i;
			md_hashmap_add(&frag_size,  key, 1u);
			md_hashmap_add(&frag_first, key, (uint32_t)i);
		}
	}

	for (size_t k = 0; k < pot->num_charges; ++k) {
		if (md_str_empty(pot->charges[k].fragment_name)) {
			MD_LOG_ERROR("POT: @charges row %zu names no fragment type", k + 1);
			goto done;
		}
		vlx_mm_frag_type_t* type = vlx_mm_frag_type(&types, &type_map, pot->charges[k].fragment_name, temp_alloc);
		md_array_push(type->charge_rows, (uint32_t)k, temp_alloc);
	}
	for (size_t k = 0; k < pot->num_polarizabilities; ++k) {
		if (md_str_empty(pot->polarizabilities[k].fragment_name)) {
			MD_LOG_ERROR("POT: @polarizabilities row %zu names no fragment type", k + 1);
			goto done;
		}
		vlx_mm_frag_type_t* type = vlx_mm_frag_type(&types, &type_map, pot->polarizabilities[k].fragment_name, temp_alloc);
		md_array_push(type->polarizability_rows, (uint32_t)k, temp_alloc);
	}

	// Every fragment against its type, once, from its first site
	for (size_t i = 0; i < num_sites; ++i) {
		if (first[i] != i) continue;
		const md_pot_site_t* site = &pot->sites[i];
		const size_t size = *(const uint32_t*)md_hashmap_get(&frag_size, (uint64_t)(uint32_t)site->fragment_id);
		const vlx_mm_frag_type_t* type = vlx_mm_frag_type(&types, &type_map, site->fragment_name, temp_alloc);
		const size_t num_q = md_array_size(type->charge_rows);
		const size_t num_a = md_array_size(type->polarizability_rows);
		if ((num_q && num_q != size) || (num_a && num_a != size)) {
			MD_LOG_ERROR("POT: fragment %d of type '" MD_STR_FMT "' has %zu sites, but the type has %zu charges and %zu polarizabilities",
				site->fragment_id, MD_STR_ARG(site->fragment_name), size, num_q, num_a);
			goto done;
		}
	}

	mm->charge         = md_alloc(alloc, sizeof(double) * num_sites);
	mm->polarizability = md_alloc(alloc, sizeof(double) * num_sites);
	mm->polarizable    = md_alloc(alloc, sizeof(bool)   * num_sites);
	mm->num_polarizable = 0;
	for (size_t i = 0; i < num_sites; ++i) {
		const vlx_mm_frag_type_t* type = vlx_mm_frag_type(&types, &type_map, pot->sites[first[i]].fragment_name, temp_alloc);
		const uint32_t k = local_idx[i];
		mm->charge[i] = md_array_size(type->charge_rows) ? pot->charges[type->charge_rows[k]].charge : 0.0;

		double iso = 0.0;
		if (md_array_size(type->polarizability_rows)) {
			// The trace alone, which does not depend on how the off diagonal is packed - see the
			// warning on MD_POT_ALPHA_*
			const double* a = pot->polarizabilities[type->polarizability_rows[k]].alpha;
			iso = (a[MD_POT_ALPHA_XX] + a[MD_POT_ALPHA_YY] + a[MD_POT_ALPHA_ZZ]) / 3.0;
		}
		mm->polarizability[i] = iso;
		mm->polarizable[i] = vlx_mm_site_polarizable(pot->sites[first[i]].fragment_name, md_array_size(type->polarizability_rows) > 0, iso);
		mm->num_polarizable += mm->polarizable[i];
	}
	result = true;

done:
	md_temp_end(temp);
	return result;
}

typedef struct vlx_mm_site_key_t {
	int32_t  fragment_id;
	uint32_t row;
} vlx_mm_site_key_t;

static int vlx_mm_site_key_cmp(const void* a, const void* b) {
	const vlx_mm_site_key_t* x = (const vlx_mm_site_key_t*)a;
	const vlx_mm_site_key_t* y = (const vlx_mm_site_key_t*)b;
	if (x->fragment_id != y->fragment_id) return x->fragment_id < y->fragment_id ? -1 : 1;
	return x->row < y->row ? -1 : (x->row > y->row);
}

// The order the sites become atoms in: the fragments by NUMBER, and a fragment's sites as the file
// lists them (the order their parameters are taken in, see vlx_mm_resolve_parameters).
//
// The file's own order is not a sequence. VeloxChem writes the fragments grouped by how they are
// embedded - the polarizable ones, then the non-polarizable ones - so a peptide the polarizable
// region cuts through comes out as residues 2, 6, 8, 15, (a water), 1, 3, 4, 5, 7, 9, ... As atoms
// in that order it would be no molecule at all: a molecule is a contiguous range of components,
// and a backbone a run of consecutive residues within one. The fragment number is what identifies
// a fragment (VeloxChem groups the sites by it, so no two fragments share one), and it is the
// residue number of the structure the potential was cut from.
static void vlx_mm_order_sites(vlx_mm_t* mm, md_allocator_i* alloc) {
	const md_pot_t* pot = &mm->pot;
	const size_t num_sites = pot->num_sites;

	md_temp_scope_t temp = md_temp_begin_avoid(alloc);
	vlx_mm_site_key_t* keys = md_temp_alloc_array(temp, vlx_mm_site_key_t, num_sites);
	for (size_t i = 0; i < num_sites; ++i) {
		keys[i].fragment_id = pot->sites[i].fragment_id;
		keys[i].row         = (uint32_t)i;
	}
	qsort(keys, num_sites, sizeof(vlx_mm_site_key_t), vlx_mm_site_key_cmp);

	mm->order = md_alloc(alloc, sizeof(uint32_t) * num_sites);
	for (size_t k = 0; k < num_sites; ++k) {
		mm->order[k] = keys[k].row;
	}
	md_temp_end(temp);
}

// Reads the potential the SCF settings name, when they name one. Never fails the load: what went
// wrong is logged, and the load goes on without the environment. A SUPPLEMENTAL load leaves it out
// altogether - the sites would have to become atoms, and that system's atoms are not this reader's.
static void vlx_read_mm_environment(vlx_t* vlx, hid_t scf_handle, md_str_t filename, bool supplemental) {
	MD_ASSERT(vlx);
	md_memset(&vlx->mm, 0, sizeof(vlx->mm));

	if (!h5_link_exists(scf_handle, "potfile")) {
		return;
	}
	md_str_t ref = {0};
	if (!h5_read_str(&ref, scf_handle, "potfile", vlx->arena)) {
		return;
	}
	ref = md_str_trim(ref);
	if (md_str_empty(ref)) {
		return;
	}

	if (supplemental) {
		MD_LOG_INFO("VeloxChem: the embedding environment ('" MD_STR_FMT "') is only added when the file is opened on its own", MD_STR_ARG(ref));
		return;
	}

	const md_str_t ext = md_path_ext(ref);
	if (md_str_eq_ignore_case(ext, MD_STR_LIT("json"))) {
		MD_LOG_INFO("VeloxChem: the embedding potential '" MD_STR_FMT "' is a PyFraME JSON file, which is not read; the environment is not added", MD_STR_ARG(ref));
		return;
	}

	char path[2048];
	if (!vlx_resolve_potfile(path, sizeof(path), filename, ref)) {
		MD_LOG_INFO("VeloxChem: the embedding potential '" MD_STR_FMT "' was not found beside '" MD_STR_FMT "'; the environment is not added", MD_STR_ARG(ref), MD_STR_ARG(filename));
		return;
	}

	if (!md_pot_parse_file(&vlx->mm.pot, md_str_from_cstr(path), vlx->arena)) {
		MD_LOG_ERROR("VeloxChem: failed to parse the embedding potential '%s'; the environment is not added", path);
		md_memset(&vlx->mm, 0, sizeof(vlx->mm));
		return;
	}

	if (!vlx_mm_resolve_parameters(&vlx->mm, vlx->arena)) {
		MD_LOG_ERROR("VeloxChem: '%s' is not the potential this calculation ran with; the environment is not added", path);
		md_memset(&vlx->mm, 0, sizeof(vlx->mm));
		return;
	}

	// A run that kept its induced dipoles kept one per polarizable site of the potential it ran with
	// (see VLX_H5_INDUCED_DIPOLES), so the count is a check of this file against that run which
	// nothing else in the .h5 offers.
	const size_t num_induced = h5_induced_dipole_count(scf_handle);
	if (num_induced > 0 && num_induced != vlx->mm.num_polarizable) {
		MD_LOG_ERROR("VeloxChem: the calculation has %zu induced dipoles, but '%s' has %zu polarizable sites; it is not the potential this calculation ran with, and the environment is not added",
			num_induced, path, vlx->mm.num_polarizable);
		md_memset(&vlx->mm, 0, sizeof(vlx->mm));
		return;
	}

	vlx_mm_order_sites(&vlx->mm, vlx->arena);
	vlx->mm.count = vlx->mm.pot.num_sites;
	MD_LOG_INFO("VeloxChem: %zu embedding sites read from '%s'", vlx->mm.count, path);
}

// An environment of SAMPLES: the sites of N snapshots of a fluctuating environment around the same QM region,
// each charge and induced dipole weighted 1/N, so that the potential of all of them is the average of the
// snapshots' (pe_frame_total.py, which merges VeloxChem's per frame results). The file says which rows are of
// which sample in pe_frame_total/frame_site_count: [N] integers, the number of consecutive rows of the potential
// file each sample contributes, in row order. Published per site as atom/embedding_sample, so that what the
// average is made of - how far the samples scatter about it - can be told from it. Absent, or not adding up to
// the sites: no samples, logged, and the environment is unaffected.
#define VLX_H5_SAMPLE_SITE_COUNT "pe_frame_total/frame_site_count"

static void vlx_read_mm_samples(vlx_t* vlx, hid_t file_handle) {
	vlx_mm_t* mm = &vlx->mm;
	if (mm->pot.num_sites == 0 || !h5_link_exists(file_handle, VLX_H5_SAMPLE_SITE_COUNT)) {
		return;
	}
	size_t dim[2] = {0};
	if (h5_read_dataset_dims(dim, 2, file_handle, VLX_H5_SAMPLE_SITE_COUNT) != 1 || dim[0] == 0) {
		MD_LOG_ERROR("VeloxChem: " VLX_H5_SAMPLE_SITE_COUNT " is not a list of site counts; the samples are not read");
		return;
	}
	const size_t num_samples = dim[0];
	md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
	int64_t* count = md_temp_alloc_array(temp, int64_t, num_samples);
	if (!h5_read_dataset_data(count, num_samples, file_handle, H5T_NATIVE_INT64, VLX_H5_SAMPLE_SITE_COUNT)) {
		MD_LOG_ERROR("VeloxChem: failed to read " VLX_H5_SAMPLE_SITE_COUNT);
		goto done;
	}
	size_t total = 0;
	for (size_t s = 0; s < num_samples; ++s) {
		if (count[s] <= 0) {
			MD_LOG_ERROR("VeloxChem: sample %zu of " VLX_H5_SAMPLE_SITE_COUNT " has no sites; the samples are not read", s);
			goto done;
		}
		total += (size_t)count[s];
	}
	if (total != mm->pot.num_sites) {
		MD_LOG_ERROR("VeloxChem: the samples of " VLX_H5_SAMPLE_SITE_COUNT " count %zu sites, the potential %zu; the samples are not read",
			total, mm->pot.num_sites);
		goto done;
	}
	mm->sample = md_alloc(vlx->arena, sizeof(uint32_t) * total);
	for (size_t s = 0, row = 0; s < num_samples; ++s) {
		for (int64_t i = 0; i < count[s]; ++i) {
			mm->sample[row++] = (uint32_t)s;
		}
	}
	mm->num_samples = num_samples;
	MD_LOG_INFO("VeloxChem: the embedding environment is %zu samples", num_samples);
done:
	md_temp_end(temp);
}

// The fragment's residue. VeloxChem names the fragments it writes '<residue>_pe' and '<residue>_npe'
// (EnsembleDriver.write_pot_files): the tag says HOW a fragment is embedded, which the polarizability
// column carries, not WHAT it is, which is what a component's name says - and a label holds 6
// characters, so 'HOH_npe' would not survive anyway. A name without the tag is used as written.
static md_str_t vlx_mm_residue_name(md_str_t fragment_name) {
	if (md_str_ends_with(fragment_name, MD_STR_LIT("_npe")) && fragment_name.len > 4) {
		return md_str_substr(fragment_name, 0, fragment_name.len - 4);
	}
	if (md_str_ends_with(fragment_name, MD_STR_LIT("_pe")) && fragment_name.len > 3) {
		return md_str_substr(fragment_name, 0, fragment_name.len - 3);
	}
	return fragment_name;
}

// The sites as atoms of the system, from atom index 'offset' on: AFTER the QM atoms, so a QM atom's
// index is its system index and the standalone identity between the two spaces still holds (see
// vlx_publish_atom_system_index). A fragment is a component, named for its residue and numbered by its
// fragment number, and the components follow those numbers (vlx_mm_order_sites). A site without an element is an expansion point of the potential rather than an
// atom (a LoProp bond midpoint): a virtual site, which belongs to its fragment and forms no bonds.
//
// Components cover every atom from the first or there are none (system_invariants.h), so the QM
// atoms become one as well: "QM", the region as a whole. The file says nothing finer about them - no
// residues, no names - and the region is the thing one wants to select against its environment.
static void vlx_system_append_mm(vlx_t* vlx, md_system_state_t* state, size_t offset) {
	md_system_t* sys = vlx->sys;
	const md_pot_t* pot = &vlx->mm.pot;
	const double to_angstrom = md_pot_unit_to_angstrom(pot->unit);
	const md_particle_type_flags_t vsite = md_particle_type_flags_set_particle_kind(MD_PARTICLE_TYPE_FLAG_NONE, MD_PARTICLE_VIRTUAL_SITE);

	MD_ASSERT(sys->residue.count == 0);
	md_array_push(sys->residue.atom_offset, 0u, sys->alloc);
	md_array_push(sys->residue.name,     md_label_make(MD_STR_LIT("QM")), sys->alloc);
	md_array_push(sys->residue.seq_id, (md_sequence_id_t)0, sys->alloc);
	sys->residue.count += 1;

	for (size_t k = 0; k < pot->num_sites; ++k) {
		const md_pot_site_t* site = &pot->sites[vlx->mm.order[k]];
		const size_t atom_idx = offset + k;

		const md_str_t sym  = md_str_from_cstr(site->element);
		const md_str_t name = md_str_empty(site->atom_name) ? sym : site->atom_name;
		const md_atomic_number_t z = md_atomic_number_from_symbol(sym, true);

		md_particle_type_idx_t type_idx = z ?
			md_particle_type_find_or_add(&sys->atom.type, name, z, md_atomic_number_mass(z), md_atomic_number_vdw_radius(z), md_atomic_number_cpk_color(z), 0, sys->alloc) :
			md_particle_type_find_or_add(&sys->atom.type, name, 0, 0.0f, 0.0f, 0, vsite, sys->alloc);
		sys->atom.type_idx[atom_idx] = type_idx;

		state->xyz[atom_idx] = md_float3_set((float)(site->coord[0] * to_angstrom), (float)(site->coord[1] * to_angstrom), (float)(site->coord[2] * to_angstrom));

		// Every site has a fragment number, vlx_mm_resolve_parameters made sure of it, and a fragment's
		// sites are adjacent in this order however the file scattered them
		if (k == 0 || site->fragment_id != pot->sites[vlx->mm.order[k - 1]].fragment_id) {
			md_array_push(sys->residue.atom_offset, (uint32_t)atom_idx, sys->alloc);
			md_array_push(sys->residue.name,     md_label_make(vlx_mm_residue_name(site->fragment_name)), sys->alloc);
			md_array_push(sys->residue.seq_id, (md_sequence_id_t)site->fragment_id, sys->alloc);
					sys->residue.count += 1;
		}
	}
	md_array_push(sys->residue.atom_offset, (uint32_t)(offset + pot->num_sites), sys->alloc);	// Sentinel

	vlx->mm.in_system = true;
}

// The embedding parameters as columns over the SYSTEM's atoms - the domain atom/ is, and where every
// other loader puts its force field's charges - so colouring by them and summing them need nothing
// that knows about embedding. The QM atoms are not sites of the potential and carry NAN, the table's
// mark for "no value for this atom": a QM atom's classical charge is not zero, there is no such thing.
static void vlx_publish_mm(const vlx_t* vlx) {
	if (!vlx->mm.in_system || !vlx->mm.charge || !vlx->mm.polarizability) {
		return;
	}
	md_system_t* sys = vlx->sys;
	const size_t num_qm    = vlx->number_of_atoms;
	const size_t num_atoms = num_qm + vlx->mm.count;

	md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
	double* charge = md_temp_alloc_array(temp, double, num_atoms);
	double* polar  = md_temp_alloc_array(temp, double, num_atoms);
	double* sample = vlx->mm.sample ? md_temp_alloc_array(temp, double, num_atoms) : NULL;
	for (size_t i = 0; i < num_qm; ++i) {
		charge[i] = NAN;
		polar[i]  = NAN;
		if (sample) sample[i] = NAN;
	}
	// The parameters are by file row, the atoms in fragment order
	for (size_t k = 0; k < vlx->mm.count; ++k) {
		const uint32_t row = vlx->mm.order[k];
		charge[num_qm + k] = vlx->mm.charge[row];
		polar [num_qm + k] = vlx->mm.polarizability[row];
		if (sample) sample[num_qm + k] = (double)vlx->mm.sample[row];
	}

	md_qm_publish_series(sys, MD_STR_LIT("atom/charge"),         MD_STR_LIT("Embedding Charge"),         md_unit_elementary_charge(),               charge, num_atoms);
	md_qm_publish_series(sys, MD_STR_LIT("atom/polarizability"), MD_STR_LIT("Embedding Polarizability"), md_unit_pow(md_unit_bohr_radius(), 3),     polar,  num_atoms);
	// Which sample of the environment (vlx_read_mm_samples) a site is of: 0 to N-1
	if (sample) md_qm_publish_series(sys, MD_STR_LIT("atom/embedding_sample"), MD_STR_LIT("Embedding Sample"), md_unit_none(), sample, num_atoms);

	md_temp_end(temp);
}

// The induced dipoles twice over: as the file holds them, over the polarizable sites of the
// environment (vlx/scf/embedding/induced_dipole {P}), which needs nothing but the .h5 - and, when the
// sites are atoms of the system, over the SYSTEM's atoms (atom/induced_dipole {N}), where a consumer
// that knows nothing of embedding finds a per atom vector. The k-th dipole is the k-th polarizable
// site in FILE order (see VLX_H5_INDUCED_DIPOLES), which is not atom order. A non-polarizable site is a site in which nothing
// is induced, zero - as its polarizability is - while the QM atoms, which are no sites, carry NAN.
// vlx_read_mm_environment has already refused a potential whose polarizable sites do not count the
// dipoles, so the sites are in the system only when the counts agree.
//
// Never fails the load: a dataset of the wrong shape is logged and left out.
static void vlx_publish_induced_dipoles(const vlx_t* vlx, hid_t scf_handle) {
	if (!h5_link_exists(scf_handle, VLX_H5_INDUCED_DIPOLES)) {
		return;
	}
	const size_t num_sites = h5_induced_dipole_count(scf_handle);
	if (num_sites == 0) {
		MD_LOG_ERROR("VeloxChem: scf/" VLX_H5_INDUCED_DIPOLES " is not one 3-vector per polarizable site; it is not read");
		return;
	}

	md_system_t* sys = vlx->sys;
	const md_unit_t e_bohr = md_unit_elementary_charge_bohr();

	md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
	md_double3_t* mu = md_temp_alloc_array(temp, md_double3_t, num_sites);
	if (!h5_read_dataset_data(mu, num_sites * 3, scf_handle, H5T_NATIVE_DOUBLE, VLX_H5_INDUCED_DIPOLES)) {
		MD_LOG_ERROR("VeloxChem: failed to read scf/" VLX_H5_INDUCED_DIPOLES);
		goto done;
	}

	md_qm_publish_vec3_series(sys, MD_STR_LIT("vlx/scf/embedding/induced_dipole"), MD_STR_LIT("Induced Dipole"), e_bohr, mu, num_sites);

	if (vlx->mm.in_system && vlx->mm.num_polarizable == num_sites) {
		const size_t num_qm    = vlx->number_of_atoms;
		const size_t num_atoms = num_qm + vlx->mm.count;
		md_double3_t* per_atom = md_temp_alloc_array(temp, md_double3_t, num_atoms);
		for (size_t i = 0; i < num_qm; ++i) {
			per_atom[i] = (md_double3_t){NAN, NAN, NAN};
		}
		// The dipoles follow the file rows and the atoms the fragment numbers: the file row's dipole
		// first, then each atom takes its row's
		uint32_t* dipole_of_row = md_temp_alloc_array(temp, uint32_t, vlx->mm.count);
		size_t next = 0;
		for (size_t row = 0; row < vlx->mm.count; ++row) {
			dipole_of_row[row] = vlx->mm.polarizable[row] ? (uint32_t)next++ : UINT32_MAX;
		}
		MD_ASSERT(next == num_sites);
		for (size_t k = 0; k < vlx->mm.count; ++k) {
			const uint32_t d = dipole_of_row[vlx->mm.order[k]];
			per_atom[num_qm + k] = d != UINT32_MAX ? mu[d] : (md_double3_t){0, 0, 0};
		}
		md_qm_publish_vec3_series(sys, MD_STR_LIT("atom/induced_dipole"), MD_STR_LIT("Induced Dipole"), e_bohr, per_atom, num_atoms);
	}

done:
	md_temp_end(temp);
}

// GOSTSHYP (Gaussians On Surface Tesserae Simulate HYdrostatic Pressure): the cavity of a run under
// pressure. The terms and symbols are those of the reference VeloxChem implements, Pausch, Zeller and Neudecker,
// J. Chem. Theory Comput. 2025, 21, 747 (equation numbers below are theirs). The file holds one record per
// tessera j - a point r_j on the scaled van der Waals sphere of one atom, its outward normal n_j, its (switched)
// area a_j and the Gaussian potential placed there, G_j = p_j G~_j (eq 1), with G~_j(r) = N_j exp(-ω_j |r - r_j|^2)
// the normalized Gaussian, N_j = (ω_j / π)^(3/2) (eqs 2, 3) - plus the input pressure p_inp.
// What the file calls the Gaussian's 'width' is its exponent ω_j = π ln 2 / a_j (eq 4: halved at the edge of
// the tessera taken as a disc). The amplitudes are p_j = p_inp a_j / f~_j (eq 6), of the auxiliary vectors
// g~_j = <rho|G~_j> (eq 7) and f~_j, how fast g~_j falls as G~_j moves out along n_j (eqs 8, 10). The paper
// has no name for what the file calls the 'decay length', lambda_j = g~_j / f~_j: with it the energy is
// E^GOST = sum_j p_j g~_j = p_inp sum_j a_j lambda_j (eq 5) and the effective volume V^eff = sum_j a_j lambda_j
// (eq 13), so lambda_j is the effective volume per area at the tessera.
//
// The datasets (scf/gostshyp_*): grid_points, grid_normals, grid_areas, amplitudes, widths, decay_lengths,
// grid_atom_indices (stored as doubles), and what the area of each tessera is made of, a_j = w_j R_i^2 F_j: its
// Lebedev weight w_j (the solid angle of the point, summing to 4 pi over a sphere: grid_lebedev_weights) and its
// switching F_j (grid_switching_functions). That the areas are their product is checked, and logged where not.
// Tesserae whose amplitude came out negative are dropped by VeloxChem and never stored.
//
// Never fails the load: a block of the wrong shape is logged and left out.
static double vlx_pressure_unit_to_gpa(md_str_t unit) {
	static const struct { const char* name; double to_gpa; } units[] = {
		{"GPa", 1.0}, {"MPa", 1e-3}, {"kPa", 1e-6}, {"Pa", 1e-9}, {"kbar", 0.1}, {"bar", 1e-4}, {"atm", 1.01325e-4}, {"mbar", 1e-7},
	};
	for (size_t i = 0; i < MD_COUNTOF(units); ++i) {
		if (md_str_eq_cstr_ignore_case(unit, units[i].name)) return units[i].to_gpa;
	}
	return 0.0;
}

// What the GOSTSHYP terms are per tessera and in all, from the input pressure p_inp and the tesserae (all in Angstrom),
// published beside them (each with its description, the totals per tessera marked MD_ATTRIBUTE_FLAG_EXTENSIVE, what is of
// the discretization MD_ATTRIBUTE_FLAG_SAMPLING). The
// paths are older than the paper's terms and kept, as workspaces name them; the labels are the paper's:
//   wall_energy            the tessera's GOSTSHYP energy p_j g~_j = p_inp a_j lambda_j (kJ/mol), summing to E^GOST (eq 5)
//   wall_energy_per_area   p_inp lambda_j (kJ/mol/Angstrom^2): the decay length times one number, but in the units of
//                          an energy that adds up over the surface, which is what a surface coloured by it shows
//   wall_density           g~_j = p_inp a_j lambda_j / p_j (eq 7): the density under the normalized Gaussian (e/bohr^3)
//   amplitude_per_area     p_j / a_j = p_inp / f~_j (Ha bohr)
//   buried                 1 for a tessera inside the sphere of another atom than its own (the switching keeps points
//                          where spheres overlap), else 0
// and the totals: the cavity's area sum a_j, E^GOST, the effective volume V^eff = sum a_j lambda_j = E^GOST / p_inp
// (eq 13), and the share of the area that is buried. The units are ones md_unit prints as such (an energy per area in
// kJ/mol/Angstrom^2 it prints in SI base units).
static void vlx_publish_gostshyp_wall(md_system_t* sys, double pressure_gpa, size_t count, size_t num_atoms, const md_double3_t* center,
                                      const double* area, const double* amplitude, const double* decay, const uint32_t* atom,
                                      const double* radius, const md_double3_t* atom_xyz, md_temp_scope_t temp) {
	const double b = BOHR_TO_ANGSTROM;
	const double au_pressure_gpa = 29421.02648438959;   // Eh / bohr^3 in GPa
	const double gpa_a3_kjmol = 0.602214076;            // 1 GPa Angstrom^3 in kJ/mol
	const double P_au = pressure_gpa / au_pressure_gpa;
	double* e       = md_temp_alloc_array(temp, double, count);
	double* e_area  = md_temp_alloc_array(temp, double, count);
	double* dens    = md_temp_alloc_array(temp, double, count);
	double* p_area  = md_temp_alloc_array(temp, double, count);
	double* buried  = md_temp_alloc_array(temp, double, count);
	double A = 0.0, E = 0.0, V = 0.0, A_buried = 0.0;
	for (size_t j = 0; j < count; ++j) {
		const double a_bohr2 = area[j] / (b * b), lambda_bohr = decay[j] / b;
		e[j]      = gpa_a3_kjmol * pressure_gpa * area[j] * decay[j];
		e_area[j] = gpa_a3_kjmol * pressure_gpa * decay[j];
		dens[j]   = amplitude[j] > 0.0 ? P_au * a_bohr2 * lambda_bohr / amplitude[j] : 0.0;
		p_area[j] = a_bohr2 > 0.0 ? amplitude[j] / a_bohr2 : 0.0;
		buried[j] = 0.0;
		for (size_t k = 0; k < num_atoms; ++k) {
			const double R = radius[k];
			if (k == atom[j] || !(R > 0.0)) continue;
			const double dx = center[j].x - atom_xyz[k].x, dy = center[j].y - atom_xyz[k].y, dz = center[j].z - atom_xyz[k].z;
			if (dx * dx + dy * dy + dz * dz < R * R * 0.9999) { buried[j] = 1.0; break; }
		}
		A += area[j];
		E += e[j];
		V += area[j] * decay[j];
		A_buried += buried[j] * area[j];
	}
	const md_unit_t ang   = md_unit_angstrom();
	const md_unit_t bohr  = md_unit_bohr_radius();
	const md_unit_t kjmol = md_unit_div(md_unit_scl(md_unit_joule(), 1e3), md_unit_mole());
	md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/wall_energy"), MD_STR_LIT("GOSTSHYP Energy"), kjmol, e, count, MD_ATTRIBUTE_FLAG_EXTENSIVE,
		MD_STR_LIT("The tessera's term of the GOSTSHYP energy, p_j g~_j = p_inp a_j λ_j: the input pressure times the tessera's share of "
		           "the effective volume (its area times its decay length). Sums to E^GOST. A total for the tessera: its pattern follows "
		           "the areas (GOSTSHYP Energy per Area is the density of it)."));
	md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/wall_energy_per_area"), MD_STR_LIT("GOSTSHYP Energy per Area"), md_unit_div(kjmol, md_unit_pow(md_unit_angstrom(), 2)), e_area, count, MD_ATTRIBUTE_FLAG_NONE,
		MD_STR_LIT("The GOSTSHYP energy per area at the tessera, p_inp λ_j = p_inp g~_j / f~_j: the input pressure times the decay length, "
		           "so its pattern is the decay length's, in the units of the energy it adds up to. Integrated over the cavity it is E^GOST."));
	md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/wall_density"), MD_STR_LIT("Normalized Potential g~"), md_unit_div(md_unit_elementary_charge(), md_unit_pow(bohr, 3)), dens, count, MD_ATTRIBUTE_FLAG_NONE,
		MD_STR_LIT("The normalized GOSTSHYP potential at the tessera, g~_j = <ρ|G~_j>: the electron density averaged under the tessera's "
		           "normalized Gaussian, which is the energy per unit of its amplitude (E^GOST = Σ_j p_j g~_j)."));
	md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/amplitude_per_area"), MD_STR_LIT("Amplitude per Area"), md_unit_mul(md_unit_hartree(), bohr), p_area, count, MD_ATTRIBUTE_FLAG_NONE,
		MD_STR_LIT("The amplitude over the tessera's area, p_j / a_j = p_inp / f~_j: the strength of the model potential there, free of "
		           "the tessera's size. Large where the density hardly falls as the Gaussian moves out (small f~_j)."));
	md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/buried"), MD_STR_LIT("Buried"), md_unit_none(), buried, count, MD_ATTRIBUTE_FLAG_SAMPLING,
		MD_STR_LIT("1 for a tessera inside the sphere of another atom than its own (the switching keeps such points where spheres overlap), else 0."));
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/area"), MD_STR_LIT("Cavity Area"), md_unit_pow(ang, 2), A);
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/wall_energy"), MD_STR_LIT("GOSTSHYP Energy"), kjmol, E);
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/effective_volume"), MD_STR_LIT("Effective Volume"), md_unit_pow(ang, 3), V);
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/buried_area_fraction"), MD_STR_LIT("Buried Area Fraction"), md_unit_none(), A > 0.0 ? A_buried / A : 0.0);
}

static void vlx_publish_gostshyp(const vlx_t* vlx, hid_t scf_handle) {
	if (!h5_link_exists(scf_handle, "gostshyp_grid_points")) {
		return;
	}
	md_system_t* sys = vlx->sys;
	const size_t num_atoms = vlx->number_of_atoms;

	size_t dim[2] = {0};
	if (h5_read_dataset_dims(dim, 2, scf_handle, "gostshyp_grid_points") != 2 || dim[1] != 3 || dim[0] == 0) {
		MD_LOG_ERROR("VeloxChem: scf/gostshyp_grid_points is not one 3-vector per tessera; the GOSTSHYP cavity is not read");
		return;
	}
	const size_t count = dim[0];

	md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
	md_double3_t* center = md_temp_alloc_array(temp, md_double3_t, count);
	md_double3_t* normal = md_temp_alloc_array(temp, md_double3_t, count);
	double* area      = md_temp_alloc_array(temp, double, count);
	double* amplitude = md_temp_alloc_array(temp, double, count);
	double* exponent  = md_temp_alloc_array(temp, double, count);
	double* decay     = md_temp_alloc_array(temp, double, count);
	uint32_t* atom    = md_temp_alloc_array(temp, uint32_t, count);
	double* radius    = md_temp_alloc_array(temp, double, num_atoms);
	double* weight    = md_temp_alloc_array(temp, double, count);
	double* switching = md_temp_alloc_array(temp, double, count);
	double* index     = md_temp_alloc_array(temp, double, count);

	// The atom indices are read as doubles, as the file stores them, and kept only if whole
	if (!h5_read_dataset_data(center,    count * 3, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_points") ||
	    !h5_read_dataset_data(normal,    count * 3, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_normals") ||
	    !h5_read_dataset_data(area,      count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_areas") ||
	    !h5_read_dataset_data(weight,    count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_lebedev_weights") ||
	    !h5_read_dataset_data(switching, count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_switching_functions") ||
	    !h5_read_dataset_data(index,     count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_grid_atom_indices") ||
	    !h5_read_dataset_data(amplitude, count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_amplitudes") ||
	    !h5_read_dataset_data(exponent,  count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_widths") ||
	    !h5_read_dataset_data(decay,     count,     scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_decay_lengths")) {
		MD_LOG_ERROR("VeloxChem: the GOSTSHYP tesserae are incomplete (grid points, normals, areas, Lebedev weights, switching, "
		             "atom indices, amplitudes, widths, decay lengths); the cavity is not read");
		goto done;
	}
	for (size_t j = 0; j < count; ++j) {
		if (!(index[j] >= 0.0) || index[j] != floor(index[j]) || index[j] >= (double)num_atoms) {
			MD_LOG_ERROR("VeloxChem: scf/gostshyp_grid_atom_indices holds %g, no atom of %zu; the cavity is not read", index[j], num_atoms);
			goto done;
		}
		atom[j] = (uint32_t)index[j];
	}
	double radius_scale = 0.0;
	if (!h5_read_dataset_data(&radius_scale, 1, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_tssf")) radius_scale = 0.0;

	// To the system's units: Angstrom
	const double b = BOHR_TO_ANGSTROM;
	for (size_t j = 0; j < count; ++j) {
		center[j].x *= b; center[j].y *= b; center[j].z *= b;
		area[j]     *= b * b;
		exponent[j] /= b * b;
		decay[j]    *= b;
	}

	for (size_t i = 0; i < num_atoms; ++i) radius[i] = NAN;

	// The radius of each atom's sphere, from its own tesserae: the mean of their distances from it
	{
		double* sum = md_temp_alloc_array(temp, double, num_atoms);
		uint32_t* num = md_temp_alloc_array(temp, uint32_t, num_atoms);
		for (size_t i = 0; i < num_atoms; ++i) { sum[i] = 0; num[i] = 0; }
		for (size_t j = 0; j < count; ++j) {
			if (atom[j] >= num_atoms) {
				MD_LOG_ERROR("VeloxChem: a GOSTSHYP tessera names atom %u of %zu; the cavity is not read", atom[j], num_atoms);
				goto done;
			}
			const md_double3_t x = vlx->atom_coordinates[atom[j]];
			const double dx = center[j].x - x.x, dy = center[j].y - x.y, dz = center[j].z - x.z;
			sum[atom[j]] += sqrt(dx*dx + dy*dy + dz*dz);
			num[atom[j]] += 1;
		}
		// An atom without tesserae is buried, its sphere inside the others: the radius of its element, where known,
		// else as VeloxChem makes it, the scale times the element's van der Waals radius (VeloxChem's table and
		// md_element's agree for the main group elements; not for all the transition metals)
		for (size_t i = 0; i < num_atoms; ++i) {
			if (num[i]) radius[i] = sum[i] / num[i];
		}
		for (size_t i = 0; i < num_atoms; ++i) {
			if (!isnan(radius[i])) continue;
			for (size_t k = 0; k < num_atoms; ++k) {
				if (num[k] && vlx->atomic_numbers[k] == vlx->atomic_numbers[i]) { radius[i] = radius[k]; break; }
			}
			if (isnan(radius[i]) && radius_scale > 0.0) {
				radius[i] = radius_scale * md_atomic_number_vdw_radius((md_atomic_number_t)vlx->atomic_numbers[i]);
			}
		}
	}

	// The areas against what they are made of, a_j = w_j R_i^2 F_j (both in Angstrom now)
	{
		double worst = 0.0;
		for (size_t j = 0; j < count; ++j) {
			const double R = radius[atom[j]];
			const double made = weight[j] * R * R * switching[j];
			if (made > 0.0) worst = MD_MAX(worst, fabs(area[j] / made - 1.0));
		}
		if (worst > 1e-6) {
			MD_LOG_INFO("VeloxChem: the GOSTSHYP areas are not their Lebedev weights times the sphere's radius squared times their switching (off by up to %.2g)", worst);
		}
	}

	// The pressure, in GPa (0: none, or in a unit not known)
	double pressure_gpa = 0.0;
	{
		double pressure = 0.0;
		md_str_t unit = {0};
		if (h5_read_dataset_data(&pressure, 1, scf_handle, H5T_NATIVE_DOUBLE, "pressure")) {
			double to_gpa = 1.0;
			if (h5_read_str(&unit, scf_handle, "pressure_units", vlx->arena)) {
				to_gpa = vlx_pressure_unit_to_gpa(unit);
			}
			if (to_gpa > 0.0) {
				pressure_gpa = pressure * to_gpa;
			} else {
				MD_LOG_ERROR("VeloxChem: unknown pressure unit '" MD_STR_FMT "'; the GOSTSHYP pressure is not read", MD_STR_ARG(unit));
			}
		}
	}

	{
		const md_unit_t ang  = md_unit_angstrom();
		const md_unit_t au_p = md_unit_mul(md_unit_hartree(), md_unit_pow(md_unit_bohr_radius(), 3));  // p_j g_j is a potential energy
		md_qm_publish_vec3_series(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/coordinate"), MD_STR_LIT("Tessera Coordinate"), ang, center, count);
		md_qm_publish_vec3_series(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/normal"), MD_STR_LIT("Tessera Normal"), md_unit_none(), normal, count);
		const md_attribute_flags_t ext = MD_ATTRIBUTE_FLAG_EXTENSIVE;
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/area"), MD_STR_LIT("Tessera Area"), md_unit_pow(ang, 2), area, count, ext | MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The area a_j of the tessera, its Lebedev weight times its sphere's radius squared times its switching. With its "
			           "position, the only parameter of the cavity in the GOSTSHYP equations. Sums to the cavity's area; a buried tessera's is (close to) 0."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/amplitude"), MD_STR_LIT("Amplitude"), au_p, amplitude, count, ext,
			MD_STR_LIT("The amplitude p_j = p_inp a_j / f~_j of the tessera's Gaussian potential G_j = p_j G~_j, the only parameter optimized "
			           "self-consistently. A total for the tessera: it goes with the tessera's size (Amplitude per Area is the density of it)."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/exponent"), MD_STR_LIT("Exponent ω"), md_unit_inv(md_unit_pow(ang, 2)), exponent, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The exponent ω_j = π ln 2 / a_j of the tessera's normalized Gaussian G~_j(r) = (ω_j / π)^(3/2) exp(-ω_j |r - r_j|^2): "
			           "halved at the edge of the tessera taken as a disc, wider for a larger tessera. Its 'width' in the file."));
		// the principal quantity of the tesserae (MD_ATTRIBUTE_FLAG_PRINCIPAL)
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/decay_length"), MD_STR_LIT("Decay Length"), ang, decay, count, MD_ATTRIBUTE_FLAG_PRINCIPAL,
			MD_STR_LIT("The decay length λ_j = g~_j / f~_j: the density under the tessera's Gaussian over how fast it falls as the "
			           "Gaussian moves out. The effective volume per area: V^eff = Σ_j a_j λ_j and E^GOST = p_inp V^eff. Long where the "
			           "electron density reaches far against the cavity, short where it is held in."));
		md_qm_publish_column(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/atom_index"), MD_STR_LIT("Tessera Atom"), md_unit_none(), MD_ATTRIBUTE_TYPE_U32, atom, sizeof(uint32_t), count);
		md_attributes_replace(&sys->attributes, &(md_attribute_desc_t){
			.path        = MD_STR_LIT("vlx/scf/gostshyp/sphere_radius"),
			.format      = {.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = { (uint32_t)num_atoms }},
			.unit        = ang,
			.label       = MD_STR_LIT("Cavity Sphere Radius"),
			.description = MD_STR_LIT("The radius of the cavity's sphere about each QM atom, as its tesserae lie: the Sphere Scaling Factor "
			                          "times the atom's van der Waals radius. What a VdW Surface of the cavity is made of."),
			.data        = radius,
			.byte_size   = num_atoms * sizeof(double),
		});
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/lebedev_weight"), MD_STR_LIT("Lebedev Weight"), md_unit_none(), weight, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The weight w_j of the tessera's point in the Lebedev grid of its sphere: its share of the sphere's area, before the switching."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/gostshyp/tessera/switching"), MD_STR_LIT("Switching"), md_unit_none(), switching, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The switching F_j of the tessera, from 1 to 0: how much of it is outside the other atoms' spheres. Where spheres overlap "
			           "it falls smoothly, so that the cavity's surface and its tesserae change smoothly with the geometry."));

		// How the cavity was made: the Lebedev points per sphere, the scale of the van der Waals radii and the
		// discretization (VeloxChem's 'swig': switching Gaussians, which keeps points where spheres overlap)
		double value = 0.0;
		if (h5_read_dataset_data(&value, 1, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_num_lebedev_points")) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/num_lebedev_points"), MD_STR_LIT("Lebedev Points per Sphere"), md_unit_count(), value);
		}
		if (radius_scale > 0.0) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/radius_scale"), MD_STR_LIT("Sphere Scaling Factor"), md_unit_none(), radius_scale);
		}
		// The switching of 'swig' is evaluated on the spheres grown by the extension radius r_ext (the outer cavity
		// correction, OCC, of the paper's section 2.6.2; in Ångström), and a point is kept where it is above the threshold
		if (h5_read_dataset_data(&value, 1, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_r_ext")) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/r_ext"), MD_STR_LIT("Extension Radius (OCC)"), md_unit_angstrom(), value);
		}
		if (h5_read_dataset_data(&value, 1, scf_handle, H5T_NATIVE_DOUBLE, "gostshyp_switching_thresh")) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/switching_threshold"), MD_STR_LIT("Switching Threshold"), md_unit_none(), value);
		}
		md_str_t discretization = {0};
		if (h5_read_str(&discretization, scf_handle, "gostshyp_discretization", vlx->arena)) {
			md_qm_publish_str(sys, MD_STR_LIT("vlx/scf/gostshyp/discretization"), MD_STR_LIT("Discretization"), discretization);
		}

		if (pressure_gpa > 0.0) {
			md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/pressure"), MD_STR_LIT("Pressure"), md_unit_scl(md_unit_pascal(), 1e9), pressure_gpa);
			vlx_publish_gostshyp_wall(sys, pressure_gpa, count, num_atoms, center, area, amplitude, decay, atom, radius, vlx->atom_coordinates, temp);
		}
	}

done:
	md_temp_end(temp);
}

// C-PCM: the conductor-like polarizable continuum of a run in a solvent (scf/solvation_model 'cpcm'). The cavity is the
// union of a sphere about each atom, the van der Waals radius times the radii scaling (custom radii where the run gave
// them); each sphere carries a Lebedev grid, and each point of it j a Gaussian surface charge q_j of exponent zeta_j,
// whose potential is q_j erf(zeta_j r) / r. The charges are what the solvent's polarization puts on the cavity, solved
// for against the molecule's potential there (scaled by f = (eps - 1) / (eps + x)): their potential,
// phi(r) = sum_j q_j erf(zeta_j |r - r_j|) / |r - r_j|, is the reaction field the molecule's electrons feel.
//
// The file keeps of the grid only the points (scf/cpcm_grid_points, bohr), the exponents (cpcm_zetas, 1/bohr) and the
// charges (cpcm_q, e), with the run's settings: the radii scaling, the grid levels (cpcm_grid_per_sphere/0 for the
// atoms, /1 for hydrogen), the dielectric constant and x. What else a tessera is follows from how VeloxChem made it
// (cpcmdriver.py, generate_cpcm_grid):
//   its atom      the one on whose sphere it lies, |r_j - X_i| = R_i: taken where that holds, the radii those of the
//                 atoms' points (the table's van der Waals radius times the scaling to start with)
//   its weight    the Lebedev weight w_j (summing to 4 pi over a sphere), from zeta_j = xi / (R_i sqrt(w_j)), xi the
//                 Gregersen-York constant of the sphere's grid level
//   its switching F_j = prod_{k != i} (1 - (erf(zeta_j (R_k - d_jk)) + erf(zeta_j (R_k + d_jk))) / 2), d_jk its distance
//                 from atom k: 1 in the open, falling to 0 inside another sphere (points below 1e-8 are not kept)
//   its area      a_j = w_j R_i^2 F_j
// and its outward normal is (r_j - X_i) / R_i. Published under vlx/scf/cpcm (Angstrom):
//   tessera/coordinate, normal, charge (EXTENSIVE), charge_density q_j / a_j (PRINCIPAL), area (EXTENSIVE, SAMPLING),
//   zeta, lebedev_weight, switching (SAMPLING), atom_index; sphere_radius per atom; and the settings, the cavity's area
//   and the total charge.
//
// Never fails the load: what does not add up is logged and left out.
static double vlx_cpcm_xi(double num_points) {
	// Gregersen and York, J. Chem. Phys. 122, 194110 (2005), as VeloxChem tabulates them (get_zeta_dict)
	static const struct { double n, xi; } table[] = {
		{50, 4.89250673295}, {110, 4.90101060987}, {194, 4.90337644248}, {302, 4.90498088169}, {434, 4.90567349080},
		{590, 4.90624071359}, {770, 4.90656435779}, {974, 4.90685167998}, {2030, 4.90744499142},
	};
	for (size_t i = 0; i < MD_COUNTOF(table); ++i) {
		if (table[i].n == num_points) return table[i].xi;
	}
	return 0.0;
}

static void vlx_publish_cpcm(const vlx_t* vlx, hid_t scf_handle) {
	if (!h5_link_exists(scf_handle, "cpcm_grid_points") || !h5_link_exists(scf_handle, "cpcm_q")) {
		return;
	}
	md_system_t* sys = vlx->sys;
	const size_t num_atoms = vlx->number_of_atoms;

	size_t dim[2] = {0};
	if (h5_read_dataset_dims(dim, 2, scf_handle, "cpcm_grid_points") != 2 || dim[1] != 3 || dim[0] == 0 || num_atoms == 0) {
		MD_LOG_ERROR("VeloxChem: scf/cpcm_grid_points is not one 3-vector per point; the C-PCM cavity is not read");
		return;
	}
	const size_t count = dim[0];

	md_temp_scope_t temp = md_temp_begin_avoid(vlx->arena);
	md_double3_t* center = md_temp_alloc_array(temp, md_double3_t, count);
	md_double3_t* normal = md_temp_alloc_array(temp, md_double3_t, count);
	double* charge    = md_temp_alloc_array(temp, double, count);
	double* zeta      = md_temp_alloc_array(temp, double, count);
	double* weight    = md_temp_alloc_array(temp, double, count);
	double* switching = md_temp_alloc_array(temp, double, count);
	double* area      = md_temp_alloc_array(temp, double, count);
	double* sigma     = md_temp_alloc_array(temp, double, count);
	uint32_t* atom    = md_temp_alloc_array(temp, uint32_t, count);
	double* radius    = md_temp_alloc_array(temp, double, num_atoms);
	double* sum       = md_temp_alloc_array(temp, double, num_atoms);
	uint32_t* num     = md_temp_alloc_array(temp, uint32_t, num_atoms);

	if (!h5_read_dataset_data(center, count * 3, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_grid_points") ||
	    !h5_read_dataset_data(charge, count,     scf_handle, H5T_NATIVE_DOUBLE, "cpcm_q") ||
	    !h5_read_dataset_data(zeta,   count,     scf_handle, H5T_NATIVE_DOUBLE, "cpcm_zetas")) {
		MD_LOG_ERROR("VeloxChem: the C-PCM points are incomplete (grid points, charges, exponents); the cavity is not read");
		goto done;
	}

	double scaling = 0.0, epsilon = 0.0, x = 0.0, level_atom = 0.0, level_h = 0.0;
	h5_read_dataset_data(&scaling,    1, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_radii_scaling");
	h5_read_dataset_data(&epsilon,    1, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_epsilon");
	h5_read_dataset_data(&x,          1, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_x");
	h5_read_dataset_data(&level_atom, 1, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_grid_per_sphere/0");
	h5_read_dataset_data(&level_h,    1, scf_handle, H5T_NATIVE_DOUBLE, "cpcm_grid_per_sphere/1");

	// To the system's units, Angstrom, as the atoms are
	const double b = BOHR_TO_ANGSTROM;
	for (size_t j = 0; j < count; ++j) {
		center[j].x *= b; center[j].y *= b; center[j].z *= b;
		zeta[j] /= b;
	}

	// The atom of each point: the sphere it lies on. Taken with the table's radii times the scaling, then again with
	// the radii of the points so found, which are the run's whatever its table or custom radii were
	for (size_t i = 0; i < num_atoms; ++i) {
		radius[i] = (scaling > 0.0 ? scaling : 1.2) * md_atomic_number_vdw_radius((md_atomic_number_t)vlx->atomic_numbers[i]);
	}
	double worst = 0.0;
	for (int pass = 0; pass < 2; ++pass) {
		for (size_t i = 0; i < num_atoms; ++i) { sum[i] = 0.0; num[i] = 0; }
		worst = 0.0;
		for (size_t j = 0; j < count; ++j) {
			double best = HUGE_VAL, best_d = 0.0;
			uint32_t best_i = 0;
			for (size_t i = 0; i < num_atoms; ++i) {
				const md_double3_t a = vlx->atom_coordinates[i];
				const double dx = center[j].x - a.x, dy = center[j].y - a.y, dz = center[j].z - a.z;
				const double d = sqrt(dx*dx + dy*dy + dz*dz);
				const double r = fabs(d - radius[i]);
				if (r < best) { best = r; best_d = d; best_i = (uint32_t)i; }
			}
			atom[j] = best_i;
			sum[best_i] += best_d;
			num[best_i] += 1;
			worst = MD_MAX(worst, best);
		}
		for (size_t i = 0; i < num_atoms; ++i) {
			if (num[i]) radius[i] = sum[i] / num[i];
		}
	}
	// An atom without points is buried: the radius of its element where some atom of it has points, else the table's
	for (size_t i = 0; i < num_atoms; ++i) {
		if (num[i]) continue;
		for (size_t k = 0; k < num_atoms; ++k) {
			if (num[k] && vlx->atomic_numbers[k] == vlx->atomic_numbers[i]) { radius[i] = radius[k]; break; }
		}
	}
	if (worst > 1e-3) {
		MD_LOG_INFO("VeloxChem: a C-PCM point lies %.2g Angstrom off the sphere of its atom", worst);
	}

	// The weights, the switching, the areas and the normals
	{
		double worst_w = 0.0;
		for (size_t j = 0; j < count; ++j) {
			const uint32_t i = atom[j];
			const md_double3_t a = vlx->atom_coordinates[i];
			const double R = radius[i];
			const double xi = vlx_cpcm_xi(vlx->atomic_numbers[i] == 1 ? level_h : level_atom);
			weight[j] = (xi > 0.0 && zeta[j] > 0.0) ? (xi / (R * zeta[j])) * (xi / (R * zeta[j])) : 0.0;
			double F = 1.0;
			for (size_t k = 0; k < num_atoms; ++k) {
				if (k == i) continue;
				const md_double3_t c = vlx->atom_coordinates[k];
				const double dx = center[j].x - c.x, dy = center[j].y - c.y, dz = center[j].z - c.z;
				const double d = sqrt(dx*dx + dy*dy + dz*dz);
				F *= 1.0 - 0.5 * (erf(zeta[j] * (radius[k] - d)) + erf(zeta[j] * (radius[k] + d)));
			}
			switching[j] = F;
			area[j] = weight[j] * R * R * F;
			sigma[j] = area[j] > 0.0 ? charge[j] / area[j] : 0.0;
			const double inv = R > 0.0 ? 1.0 / R : 0.0;
			normal[j] = (md_double3_t){ (center[j].x - a.x) * inv, (center[j].y - a.y) * inv, (center[j].z - a.z) * inv };
			worst_w = MD_MAX(worst_w, weight[j]);
		}
		if (worst_w == 0.0) {
			MD_LOG_INFO("VeloxChem: the C-PCM grid level is not one of VeloxChem's; the points' areas are not known");
		}
	}

	{
		const md_unit_t ang = md_unit_angstrom();
		const md_unit_t e   = md_unit_elementary_charge();
		const md_attribute_flags_t ext = MD_ATTRIBUTE_FLAG_EXTENSIVE;
		double A = 0.0, Q = 0.0;
		for (size_t j = 0; j < count; ++j) { A += area[j]; Q += charge[j]; }

		md_qm_publish_vec3_series(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/coordinate"), MD_STR_LIT("Tessera Coordinate"), ang, center, count);
		md_qm_publish_vec3_series(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/normal"), MD_STR_LIT("Tessera Normal"), md_unit_none(), normal, count);
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/charge"), MD_STR_LIT("Surface Charge"), e, charge, count, ext,
			MD_STR_LIT("The charge q_j the polarized solvent puts on the cavity at the tessera, smeared as a Gaussian: its potential is "
			           "q_j erf(ζ_j r) / r. Opposite in sign to the molecule's potential there. A total for the tessera: its pattern "
			           "follows the areas (Surface Charge Density is the density of it)."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/charge_density"), MD_STR_LIT("Surface Charge Density"), md_unit_div(e, md_unit_pow(ang, 2)), sigma, count, MD_ATTRIBUTE_FLAG_PRINCIPAL,
			MD_STR_LIT("The solvent's polarization charge per area at the tessera, σ_j = q_j / a_j: negative where the molecule's "
			           "potential on the cavity is positive, positive where it is negative, as a conductor's would be, scaled by "
			           "(ε - 1) / (ε + x)."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/area"), MD_STR_LIT("Tessera Area"), md_unit_pow(ang, 2), area, count, ext | MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The area a_j of the tessera: its Lebedev weight times its sphere's radius squared times its switching. Sums to "
			           "the cavity's area."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/zeta"), MD_STR_LIT("Exponent ζ"), md_unit_inv(ang), zeta, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The exponent ζ_j of the tessera's Gaussian charge, (ζ_j² / π)^(3/2) exp(-ζ_j² |r - r_j|²): ξ / (R sqrt(w_j)), "
			           "narrower for a smaller tessera."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/lebedev_weight"), MD_STR_LIT("Lebedev Weight"), md_unit_none(), weight, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The tessera's Lebedev weight w_j, the solid angle of its point: 4π over a whole sphere."));
		md_qm_publish_series_ex(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/switching"), MD_STR_LIT("Switching"), md_unit_none(), switching, count, MD_ATTRIBUTE_FLAG_SAMPLING,
			MD_STR_LIT("The tessera's switching F_j: 1 in the open, falling to 0 as the point goes into another atom's sphere, which "
			           "makes its charge and area vanish smoothly there."));
		md_qm_publish_column(sys, MD_STR_LIT("vlx/scf/cpcm/tessera/atom_index"), MD_STR_LIT("Tessera Atom"), md_unit_none(), MD_ATTRIBUTE_TYPE_U32, atom, sizeof(uint32_t), count);
		md_attributes_replace(&sys->attributes, &(md_attribute_desc_t){
			.path        = MD_STR_LIT("vlx/scf/cpcm/sphere_radius"),
			.format      = {.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = { (uint32_t)num_atoms }},
			.unit        = ang,
			.label       = MD_STR_LIT("Cavity Sphere Radius"),
			.description = MD_STR_LIT("The radius of the cavity's sphere about each atom, as its tesserae lie: the radii scaling times "
			                          "the atom's van der Waals radius (or the run's own radius). What a VdW Surface of the cavity is made of."),
			.data        = radius,
			.byte_size   = num_atoms * sizeof(double),
		});

		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/area"), MD_STR_LIT("Cavity Area"), md_unit_pow(ang, 2), A);
		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/total_charge"), MD_STR_LIT("Total Surface Charge"), e, Q);
		if (epsilon > 0.0) md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/epsilon"), MD_STR_LIT("Dielectric Constant"), md_unit_none(), epsilon);
		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/x"), MD_STR_LIT("x"), md_unit_none(), x);
		if (scaling > 0.0) md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/radius_scale"), MD_STR_LIT("Radii Scaling"), md_unit_none(), scaling);
		if (level_atom > 0.0) md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/num_lebedev_points"), MD_STR_LIT("Lebedev Points per Sphere"), md_unit_count(), level_atom);
		if (level_h > 0.0) md_qm_publish_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/num_lebedev_points_h"), MD_STR_LIT("Lebedev Points per Hydrogen"), md_unit_count(), level_h);
	}

done:
	md_temp_end(temp);
}

// Defined beside vlx_parse_file. Both readers call it straight after the core block.
static bool vlx_resolve_basis_set(vlx_t* vlx, md_str_t filename);

// The file as it is being read: the orbitals and the response vectors are read from it again later, on demand, and
// have to be able to tell whether it is still this file holding this calculation (READ FROM THE FILE ON DEMAND).
static void vlx_note_file(vlx_t* vlx, md_str_t filename, hid_t file_id) {
	vlx->filename = md_alloc_str(vlx->arena, filename);
	md_file_info_extract_from_path(filename, &vlx->file_info);
	if (!vlx_h5_identity(&vlx->identity, file_id)) {
		MD_LOG_DEBUG("VeloxChem: '" MD_STR_FMT "' does not state its nuclear charges, coordinates and basis set at its root", MD_STR_ARG(filename));
	}
}

static bool vlx_read_scf_results(vlx_t* vlx, md_str_t filename, md_system_state_t* state) {
	MD_ASSERT(vlx);

	// Ensure a zero terminated string for interfacing to HDF5
	char buf[2048];
	md_str_copy_to_char_buf(buf, sizeof(buf), filename);

	h5_error_scope_t h5_err_scope = h5_error_scope_begin();

	// Open an existing file
	hid_t file_id = H5Fopen(buf, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Could not open HDF5 file: '"MD_STR_FMT"'", MD_STR_ARG(filename));
		h5_error_scope_end(h5_err_scope);
		return false;
	}

	bool result = false;

	if (!h5_read_core_data(vlx, file_id)) {
		goto done;
	}

	// The basis set straight after the core block that names it, and ahead of every block carrying
	// AO-indexed data, so those are checked against the basis rather than against one another.
	if (!vlx_resolve_basis_set(vlx, filename)) {
		goto done;
	}

	vlx_note_file(vlx, filename, file_id);

	// Before the system is built: the embedding's sites become atoms of it. The SCF settings of this
	// layout are at the root.
	vlx_read_mm_environment(vlx, file_id, filename, state == NULL);

	if (!vlx_system_begin(vlx, state)) {
		goto done;
	}

	if (!h5_read_scf_data(vlx, file_id)) {
		goto done;
	}

	result = true;
done:
	H5Fclose(file_id);
	h5_error_scope_end(h5_err_scope);

	return result;
}

// This is the newest version of the file format where everything is contained within a single h5 file
static bool h5_read_xps_data(vlx_t* vlx, hid_t handle);

static bool vlx_read_h5_file(vlx_t* vlx, md_str_t filename, md_system_state_t* state) {
	MD_ASSERT(vlx);

	// Ensure a zero terminated string for interfacing to HDF5
	char buf[2048];
	md_str_copy_to_char_buf(buf, sizeof(buf), filename);

	h5_error_scope_t h5_err_scope = h5_error_scope_begin();

	// Open an existing file
	hid_t file_id = H5Fopen(buf, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Could not open HDF5 file: '"MD_STR_FMT"'", MD_STR_ARG(filename));
		h5_error_scope_end(h5_err_scope);
		return false;
	}

	bool result = false;

	// The core block first, and the system built from it before anything else is read: from here on
	// every reader publishes into vlx->sys as it goes, so the table has to exist and must not be
	// reset again afterwards.
	if (!h5_read_core_data(vlx, file_id)) {
		goto done;
	}

	// The basis set straight after the core block that names it, and ahead of every block carrying
	// AO-indexed data, so those are checked against the basis rather than against one another.
	if (!vlx_resolve_basis_set(vlx, filename)) {
		goto done;
	}

	vlx_note_file(vlx, filename, file_id);

	// The embedding environment ahead of the system, as its sites become atoms of it. It is named in
	// the SCF settings, which the SCF block below reads for everything else.
	if (h5_link_exists(file_id, "scf")) {
		hid_t scf_id = H5Gopen(file_id, "scf", H5P_DEFAULT);
		if (scf_id != H5I_INVALID_HID) {
			vlx_read_mm_environment(vlx, scf_id, filename, state == NULL);
			H5Gclose(scf_id);
		}
	}
	vlx_read_mm_samples(vlx, file_id);

	if (!vlx_system_begin(vlx, state)) {
		goto done;
	}

	// SCF
	{
		if (H5Lexists(file_id, "scf", H5P_DEFAULT) > 0) {
			hid_t scf_id = H5Gopen(file_id, "scf", H5P_DEFAULT);
			if (scf_id != H5I_INVALID_HID) {
				result = h5_read_scf_data(vlx, scf_id);
				H5Gclose(scf_id);
				if (!result) goto done;
			}
		}
	}

	// VIB
    {
        if (H5Lexists(file_id, "vib", H5P_DEFAULT) > 0) {
            hid_t vib_id = H5Gopen(file_id, "vib", H5P_DEFAULT);
            if (vib_id != H5I_INVALID_HID) {
                result = h5_read_vib_data(vlx, vib_id);
                H5Gclose(vib_id);
                if (!result) goto done;
            }
        }
    }

	// OPT
	{
		if (H5Lexists(file_id, "opt", H5P_DEFAULT) > 0) {
			hid_t opt_id = H5Gopen(file_id, "opt", H5P_DEFAULT);
			if (opt_id != H5I_INVALID_HID) {
				result = h5_read_opt_data(vlx, opt_id);
				H5Gclose(opt_id);
				if (!result) goto done;
			}
		}
	}

	// RSP
	{
		if (H5Lexists(file_id, "rsp", H5P_DEFAULT) > 0) {
			hid_t rsp_id = H5Gopen(file_id, "rsp", H5P_DEFAULT);
			if (rsp_id != H5I_INVALID_HID) {
				result = h5_read_rsp_data(vlx, rsp_id);
				H5Gclose(rsp_id);
				if (!result) goto done;
			}
		}
	}

	// XPS. Optional top level group, independent of the response block: XPS is delta-SCF, so it may
	// appear alongside any vlx_rsp_type_t or with no response data at all.
	{
		if (H5Lexists(file_id, "xps", H5P_DEFAULT) > 0) {
			hid_t xps_id = H5Gopen(file_id, "xps", H5P_DEFAULT);
			if (xps_id != H5I_INVALID_HID) {
				result = h5_read_xps_data(vlx, xps_id);
				H5Gclose(xps_id);
				if (!result) goto done;
			}
		}
	}

	if (!h5_read_atomic_properties(vlx, file_id)) {
		goto done;
	}

	result = true;
done:
	H5Fclose(file_id);
	h5_error_scope_end(h5_err_scope);

	return result;
}


static inline md_str_t resolve_basis_set_ident(md_str_t input) {
	struct map_t {
        md_str_t in;
        md_str_t out;
	};

	static const struct map_t alias_table[] = {
        {MD_STR_INIT("6-31G*"),			MD_STR_INIT("6-31G_D_")},
		{MD_STR_INIT("6-31G**"),			MD_STR_INIT("6-31G_D,P_")},
		{MD_STR_INIT("6-31+G*"),			MD_STR_INIT("6-31+G_D_")},
        {MD_STR_INIT("6-31+G**"),			MD_STR_INIT("6-31+G_D,P_")},
		{MD_STR_INIT("6-31++G*"),			MD_STR_INIT("6-31++G_D_")},
		{MD_STR_INIT("6-31++G**"),			MD_STR_INIT("6-31++G_D,P_")},
        {MD_STR_INIT("6-311G*"),			MD_STR_INIT("6-311G_D_")},
		{MD_STR_INIT("6-311G**"),			MD_STR_INIT("6-311G_D,P_")},
		{MD_STR_INIT("6-311+G*"),			MD_STR_INIT("6-311+G_D_")},
        {MD_STR_INIT("6-311+G**"),			MD_STR_INIT("6-311+G_D,P_")},
		{MD_STR_INIT("6-311++G*"),			MD_STR_INIT("6-311++G_D_")},
		{MD_STR_INIT("6-311++G**"),		MD_STR_INIT("6-311++G_D,P_")},
        {MD_STR_INIT("6-31G(2DF,P)"),		MD_STR_INIT("6-31G_2DF,P_")},
		{MD_STR_INIT("6-31G(3DF,3PD)"),	MD_STR_INIT("6-31G_3DF,3PD_")},
		{MD_STR_INIT("6-311G(2DF,2PD)"),	MD_STR_INIT("6-311G_2DF,2PD_")},
        {MD_STR_INIT("6-311+G(2D,P)"),		MD_STR_INIT("6-311+G_2D,P_")},
		{MD_STR_INIT("6-311++G(2D,2P)"),	MD_STR_INIT("6-311++G_2D,2P_")},
		{MD_STR_INIT("6-311++G(3DF,3PD)"),	MD_STR_INIT("6-311++G_3DF,3PD_")},
        {MD_STR_INIT("DEF2-SV(P)"),		MD_STR_INIT("DEF2-SV_P_")},
    };

	for (size_t i = 0; i < MD_COUNTOF(alias_table); ++i) {
        if (md_str_eq(input, alias_table[i].in)) {
            return alias_table[i].out;
		}
	}

	return input;
}


static int vlx_xps_compare_entry(const void* a, const void* b) {
	const vlx_xps_entry_t* ea = (const vlx_xps_entry_t*)a;
	const vlx_xps_entry_t* eb = (const vlx_xps_entry_t*)b;
	if (ea->element != eb->element) {
		return (ea->element < eb->element) ? -1 : 1;
	}
	if (ea->ionization_energy != eb->ionization_energy) {
		return (ea->ionization_energy < eb->ionization_energy) ? -1 : 1;
	}
	return 0;
}

// XPS
//
// Layout of the optional '/xps' group:
//
//   /xps/<element symbol>/<n>/atom_index            scalar, integer
//                            /contribution          scalar, double
//                            /ionization_energy_ev  scalar, double, unit eV
//                            /is_delocalized        scalar, bool (h5py enum over int8)
//                            /mo_index              scalar, integer
//
// <n> is a flat '0'..'N-1' enumeration with no meaning beyond ordering, so it is discarded --
// entries are re-sorted by (element, ionization_energy) in vlx_xps_finalize().
//
// This pushes into vlx->xps.entries but does NOT finalize. vlx_parse_file() does that once, after
// every push, because finalizing takes pointers into an array that md_array_push may still realloc.
static bool h5_read_xps_data(vlx_t* vlx, hid_t handle) {
	md_array(vlx_xps_entry_t) entries = 0;
	MD_ASSERT(vlx);

	H5G_info_t info = { 0 };
	if (H5Gget_info(handle, &info) < 0) {
		MD_LOG_ERROR("XPS: failed to get group info");
		return false;
	}

	char name_buf[256];
	for (hsize_t i = 0; i < info.nlinks; ++i) {
		if (H5Gget_objname_by_idx(handle, i, name_buf, sizeof(name_buf)) < 0) {
			continue;
		}
		if (H5Gget_objtype_by_idx(handle, i) != H5G_GROUP) {
			continue;
		}

		const md_atomic_number_t element = md_atomic_number_from_symbol(md_str_from_cstr(name_buf), true);
		if (element == 0) {
			MD_LOG_INFO("XPS: skipping group '%s', not a recognized element symbol", name_buf);
			continue;
		}

		hid_t elem_group = H5Gopen(handle, name_buf, H5P_DEFAULT);
		if (elem_group == H5I_INVALID_HID) {
			MD_LOG_ERROR("XPS: failed to open element group '%s'", name_buf);
			continue;
		}

		hsize_t num_links = 0;
		if (H5Gget_num_objs(elem_group, &num_links) < 0) {
			MD_LOG_ERROR("XPS: failed to count entries in element group '%s'", name_buf);
			H5Gclose(elem_group);
			continue;
		}

		// Indexed by name rather than by link index, so entries are visited in numeric order
		// regardless of how HDF5 chose to order the links.
		for (hsize_t j = 0; j < num_links; ++j) {
			char idx_buf[32];
			md_snprintf(idx_buf, sizeof(idx_buf), "%i", (int)j);
			if (H5Lexists(elem_group, idx_buf, H5P_DEFAULT) <= 0) {
				continue;
			}

			hid_t entry_group = H5Gopen(elem_group, idx_buf, H5P_DEFAULT);
			if (entry_group == H5I_INVALID_HID) {
				continue;
			}

			vlx_xps_entry_t entry = {
				.atom_index = -1,
				.mo_index   = -1,
				.element    = element,
			};

			// The only field without a sensible default: an entry with no energy has nothing to plot.
			if (!h5_read_dataset_data(&entry.ionization_energy, 1, entry_group, H5T_NATIVE_DOUBLE, "ionization_energy_ev")) {
				MD_LOG_ERROR("XPS: '%s/%s' has no 'ionization_energy_ev', skipping entry", name_buf, idx_buf);
				H5Gclose(entry_group);
				continue;
			}

			// Remaining fields are optional and keep their defaults if absent.
			h5_read_dataset_data(&entry.contribution, 1, entry_group, H5T_NATIVE_DOUBLE, "contribution");
			h5_read_dataset_data(&entry.atom_index,   1, entry_group, H5T_NATIVE_INT32,  "atom_index");
			h5_read_dataset_data(&entry.mo_index,     1, entry_group, H5T_NATIVE_INT32,  "mo_index");

			// h5py writes Python bools as an HDF5 enum with an int8 base; H5Dread converts
			// enum -> integer for us, so reading it as int8 works for both that and a plain int.
			int8_t is_delocalized = 0;
			if (h5_read_dataset_data(&is_delocalized, 1, entry_group, H5T_NATIVE_INT8, "is_delocalized")) {
				entry.is_delocalized = (is_delocalized != 0);
			}

			if (entry.atom_index >= 0 && (size_t)entry.atom_index >= vlx->number_of_atoms) {
				MD_LOG_INFO("XPS: '%s/%s' has out of range atom_index %i (%zu atoms), clearing it",
					name_buf, idx_buf, (int)entry.atom_index, vlx->number_of_atoms);
				entry.atom_index = -1;
			}

			md_array_push(entries, entry, vlx->arena);
			H5Gclose(entry_group);
		}

		H5Gclose(elem_group);
	}

	// Gathered before anything is published, because the entries are SORTED by (element, ionization
	// energy) and a sort needs them all in hand. That ordering is the whole reason the per element
	// grouping does not have to be published: entries end up as contiguous runs of equal element, so
	// a consumer wanting one element's states scans vlx/xps/element for its run. Publishing the runs
	// as well would be two representations of one fact, with nothing keeping them in agreement.
	const size_t num_entries = md_array_size(entries);
	if (num_entries > 0) {
		qsort(entries, num_entries, sizeof(vlx_xps_entry_t), vlx_xps_compare_entry);

		// The file's record has six fields of four different types, which is six sibling paths over
		// one {C} index space rather than one attribute - a value has one type. Note what this buys:
		// a consumer plotting ionization energy against contribution now hands a plotting library
		// two CONTIGUOUS arrays instead of one base pointer and a struct stride.
		//
		// The bool field is copied a byte at a time as U8; a wider bool would take the wrong byte on
		// a big endian target, so it is worth failing the build rather than the render.
		MD_STATIC_ASSERT(sizeof(bool) == 1, "XPS is_delocalized is published as a single byte");

		md_system_t* sys = vlx->sys;
		const size_t stride = sizeof(vlx_xps_entry_t);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/ionization_energy"), MD_STR_LIT("Ionization Energy"),   md_unit_electronvolt(), MD_ATTRIBUTE_TYPE_F64, &entries->ionization_energy, stride, num_entries);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/contribution"),      MD_STR_LIT("Core MO Contribution"), md_unit_none(),        MD_ATTRIBUTE_TYPE_F64, &entries->contribution,      stride, num_entries);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/atom_index"),        MD_STR_LIT("Atom Index"),           md_unit_none(),        MD_ATTRIBUTE_TYPE_I32, &entries->atom_index,        stride, num_entries);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/mo_index"),          MD_STR_LIT("MO Index"),             md_unit_none(),        MD_ATTRIBUTE_TYPE_I32, &entries->mo_index,          stride, num_entries);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/element"),           MD_STR_LIT("Atomic Number"),        md_unit_none(),        MD_ATTRIBUTE_TYPE_U8,  &entries->element,           stride, num_entries);
		md_qm_publish_column(sys, MD_STR_LIT("vlx/xps/is_delocalized"),    MD_STR_LIT("Is Delocalized"),       md_unit_none(),        MD_ATTRIBUTE_TYPE_U8,  &entries->is_delocalized,    stride, num_entries);
	}

	md_array_free(entries, vlx->arena);
	return true;
}

// Reads a file into vlx->sys. The blocks publish as they are read, so what is left to do here is
// everything that needs the whole file: resolving the basis set, moving the AO matrices into shell
// order and out of the spherical basis, and publishing what falls out of that.
// Resolves the basis set the file names, and with it what all AO-indexed data is interpreted by: the
// AO dimension (vlx->num_sph_ao) and the permutation from VeloxChem's AO order into shell order
// (vlx->ao_remap).
//
// It needs only what the core block reads from the ROOT of the file - the basis set identifier and
// the nuclear charges - which is why both readers call it straight after that block. This used to run
// after the whole file had been read, with the AO dimension taken from whichever SCF matrix happened
// to be there; a file without an SCF block then had no AO dimension at all, and its density
// properties were dropped for not matching a dimension of zero.
static bool vlx_resolve_basis_set(vlx_t* vlx, md_str_t filename) {
	MD_ASSERT(vlx);

	// No basis named: nothing AO-indexed can be interpreted. num_sph_ao stays 0, and every reader of
	// an AO matrix checks for that.
	if (md_str_empty(vlx->basis_set_ident)) {
		return true;
	}

	md_temp_scope_t temp = md_temp_begin();
	md_allocator_i* temp_alloc = md_temp_allocator(temp);
	bool result = false;

	const size_t cap = MD_KILOBYTES(16);
	md_str_writer_t sb = md_str_writer_create(temp_alloc);

	md_str_t ident = resolve_basis_set_ident(vlx->basis_set_ident);
	MD_LOG_DEBUG("Basis set ident: '" MD_STR_FMT "'", MD_STR_ARG(ident));

	char exe_buf[1024];
	md_str_t exe_path = {exe_buf, md_path_write_exe(exe_buf, sizeof(exe_buf))};

	md_str_t exe_dir = md_path_folder(exe_path);
	if (md_str_empty(exe_dir)) {
		MD_LOG_ERROR("Failed to extract executable directory");
	}

	// The basis folder beside the executable first, then the folder of the file itself.
	md_str_writer_fmt(&sb, MD_STR_FMT "%s/" MD_STR_FMT, MD_STR_ARG(exe_dir), MD_VLX_BASIS_FOLDER, MD_STR_ARG(ident));
	md_str_t basis_filepath = md_str_writer_to_str(&sb);
	md_file_t basis_file = {0};
	if (!md_file_open(&basis_file, basis_filepath, MD_FILE_READ)) {
		md_str_t folder = md_path_folder(filename);
		if (md_str_empty(folder)) {
			MD_LOG_ERROR("An error occured when extracting the path to supplied file");
			goto done;
		}
		md_str_writer_reset(&sb);
		md_str_writer_push_str(&sb, folder);
		md_str_writer_push_str(&sb, ident);
		basis_filepath = md_str_writer_to_str(&sb);
		if (!md_file_open(&basis_file, basis_filepath, MD_FILE_READ)) {
			MD_LOG_ERROR("Could not find basis file corresponding to identifier: '" MD_STR_FMT "'", MD_STR_ARG(ident));
			goto done;
		}
	}

	MD_LOG_DEBUG("Attempting to parse VLX basis set from file: '" MD_STR_FMT "'", MD_STR_ARG(basis_filepath));
	md_file_reader_t basis_reader;
	md_file_reader_init(&basis_reader, basis_file, cap, md_temp_allocator(temp));
	const bool parse_result = parse_basis_set(&vlx->basis_set, &basis_reader.r, vlx->arena);
	md_file_reader_close(&basis_reader);
	md_file_close(&basis_file);
	if (!parse_result) {
		MD_LOG_ERROR("An error occured when parsing the basis set for veloxchem data");
		goto done;
	}
	normalize_basis_set(&vlx->basis_set);

	for (size_t i = 0; i < vlx->number_of_atoms; ++i) {
		const basis_set_basis_t* atom_basis = basis_set_get_atom_basis(&vlx->basis_set, vlx->atomic_numbers[i]);
		if (atom_basis && atom_basis->max_type > MD_GTO_MAX_ANGULAR_MOMENTUM) {
			MD_LOG_ERROR("Basis set '" MD_STR_FMT "' has %c functions for atom %zu (Z = %i), past the %c functions mdlib evaluates",
				MD_STR_ARG(vlx->basis_set_ident), "SPDFGHI"[atom_basis->max_type], i, (int)vlx->atomic_numbers[i], "SPDFGHI"[MD_GTO_MAX_ANGULAR_MOMENTUM]);
			goto done;
		}
	}

	vlx->num_sph_ao = vlx_basis_num_sph_ao(vlx);
	if (vlx->num_sph_ao == 0) {
		MD_LOG_ERROR("Basis set '" MD_STR_FMT "' does not cover this molecule", MD_STR_ARG(vlx->basis_set_ident));
		goto done;
	}

	md_array_resize(vlx->ao_remap, vlx->num_sph_ao, vlx->arena);
	if (!build_ao_remap(vlx->ao_remap, vlx->num_sph_ao, vlx)) {
		MD_LOG_ERROR("Failed to build AO remap table");
		goto done;
	}

	result = true;
done:
	md_temp_end(temp);
	return result;
}

static bool vlx_parse_file(vlx_t* vlx, md_str_t filename, md_system_state_t* state) {
	bool result = false;


	if (md_str_ends_with(filename, MD_STR_LIT(".scf.results.h5"))) {
		if (!vlx_read_scf_results(vlx, filename, state)) {
			goto done;
		}
	} else if (md_str_ends_with(filename, MD_STR_LIT(".h5"))) {
		if (!vlx_read_h5_file(vlx, filename, state)) {
			goto done;
		}
	} else {
		MD_LOG_DEBUG("Unsupported file format");
		goto done;
	}

	// The orbitals were put into shell order and the Cartesian basis as they were read
	// (vlx_read_orbitals), and the density properties are read in them on demand. What is checked here
	// is that the result is what everything downstream assumes.
	if (!validate_scf_canonical_layout(vlx)) {
		goto done;
	}

	// NOTE: the AO to atom map is not built or kept here. It is a pure function of the shell list,
	// so a consumer derives it from the published basis/shell attributes with
	// md_gto_basis_ao_to_atom - the same call this file used to make on its behalf.

	result = true;
done:
	return result;
}

static inline size_t number_of_molecular_orbitals(const vlx_orbital_t* orb) {
	MD_ASSERT(orb);
	return orb->coefficients.size[0];
}

static inline size_t number_of_atomic_orbitals(const vlx_orbital_t* orb) {
	MD_ASSERT(orb);
	return orb->coefficients.size[1];
}

size_t vlx_rsp_number_of_excited_states(const vlx_t* vlx) {
	if (vlx) {
		if (vlx->rsp.type == VLX_RSP_LINEAR) {
			return vlx->rsp.number_of_frequencies;
		}
	}
	return 0;
}

const md_double3_t* vlx_rsp_electric_transition_dipole_moments(const vlx_t* vlx) {
	if (vlx) {
		return vlx->rsp.electric_transition_dipoles;
	}
	return NULL;
}

const md_double3_t* vlx_rsp_magnetic_transition_dipole_moments(const vlx_t* vlx) {
	if (vlx) {
		return vlx->rsp.magnetic_transition_dipoles;
	}
	return NULL;
}

const md_double3_t* vlx_rsp_velocity_transition_dipole_moments(const vlx_t* vlx) {
	if (vlx) {
		return vlx->rsp.velocity_transition_dipoles;
	}
	return NULL;
}

// RIXS
// @TODO: The RIXS datasets 'photon_energies', 'elastic_cross_sections', 'emission_energies',
// 'energy_losses' and the 'gamma_fwhm_ev' attribute are not yet read in vlx_parse_rsp().
// 'num_incomming_photons' and 'num_final_states' also need to be assigned from the dataset dims.
// The accessors below are thin and will start returning valid data as soon as that is in place.

bool vlx_rsp_has_nto(const vlx_t* vlx) {
	if (!vlx) return false;
	if (vlx->rsp.solution_matrix.size[0] == vlx->rsp.number_of_frequencies && vlx->rsp.solution_matrix.size[1] > 0) {
		return true;
	}
	return false;
}

// OPT

// The backing must not be a thread temp arena. The reader opens md_temp scopes of its own while it
// allocates into vlx->arena - md_temp_begin(), and md_temp_begin_avoid(vlx->arena), which does not
// see through the arena wrapper to its backing - and both hand back temp arena 0. Any page vlx->arena
// takes from that same arena inside such a scope is released again by its md_temp_end, with vlx data
// still in it, and the next temp allocation writes over it. The heap has no scopes to unwind.
vlx_t* vlx_create(md_allocator_i* backing, md_system_t* sys) {
	MD_ASSERT(backing);
	md_allocator_i* arena = md_arena_allocator_create(backing, MD_MEGABYTES(1));
	MD_ASSERT(arena);
	vlx_t* vlx = md_alloc(arena, sizeof(vlx_t));
	if (!vlx) {
		MD_LOG_ERROR("Failed to allocate memory for veloxchem object");
		md_arena_allocator_destroy(arena);
		return NULL;
	}
	md_memset(vlx, 0, sizeof(vlx_t));
	vlx->arena = arena;
	vlx->sys = sys;
	return vlx;
}

// Everything the vlx object holds lives in its arena, the object included.
void vlx_destroy(vlx_t* vlx) {
	if (vlx && vlx->arena) {
		md_arena_allocator_destroy(vlx->arena);
	}
}

// XPS


// The centre of charge, in Angstrom: where a dipole moment is drawn from.
//
// With the SCF ground state dipole, the centre of ELECTRONIC charge: nuclear charge weighted positions
// less the dipole, per electron. Without it - no SCF block, or a version that did not write the
// dipole - the electron distribution is unknown and the centre of NUCLEAR charge is used, which needs
// nothing but the root of the file and is where the electrons' centre lies for any neutral molecule
// whose dipole vanishes. Returns false only when not even that can be computed, in which case no
// dipole group is published at all - half a group is not a dipole anyone can draw.
static bool vlx_centre_of_charge(md_double3_t* out_angstrom, const vlx_t* vlx) {
	const size_t   num_atoms     = vlx_number_of_atoms(vlx);
	const md_double3_t* atom_coord    = vlx_atom_coordinates(vlx);
	const uint8_t* atomic_number = vlx_atomic_numbers(vlx);

	if (num_atoms == 0 || !atom_coord || !atomic_number) {
		return false;
	}

	// Coordinates are Angstrom while the moment is atomic units, so the nuclear term is taken to
	// bohr first and the result taken back at the end.
	double nx = 0.0, ny = 0.0, nz = 0.0, z_sum = 0.0;
	for (size_t i = 0; i < num_atoms; ++i) {
		const double z = (double)atomic_number[i];
		nx += atom_coord[i].x * ANGSTROM_TO_BOHR * z;
		ny += atom_coord[i].y * ANGSTROM_TO_BOHR * z;
		nz += atom_coord[i].z * ANGSTROM_TO_BOHR * z;
		z_sum += z;
	}

	if (vlx->scf.has_ground_state_dipole_moment) {
		const size_t num_electrons = vlx_number_of_electrons(vlx, VLX_SPIN_ALPHA) + vlx_number_of_electrons(vlx, VLX_SPIN_BETA);
		if (num_electrons == 0) {
			return false;
		}
		const md_double3_t moment = vlx_scf_ground_state_dipole_moment(vlx);
		const double  inv_ne = 1.0 / (double)num_electrons;

		out_angstrom->x = (nx - moment.x) * inv_ne * BOHR_TO_ANGSTROM;
		out_angstrom->y = (ny - moment.y) * inv_ne * BOHR_TO_ANGSTROM;
		out_angstrom->z = (nz - moment.z) * inv_ne * BOHR_TO_ANGSTROM;
		return true;
	}

	if (z_sum <= 0.0) {
		return false;
	}
	const double inv_z = 1.0 / z_sum;
	out_angstrom->x = nx * inv_z * BOHR_TO_ANGSTROM;
	out_angstrom->y = ny * inv_z * BOHR_TO_ANGSTROM;
	out_angstrom->z = nz * inv_z * BOHR_TO_ANGSTROM;
	return true;
}

// One excited state's densities as their factors (above), from attributes already on 'sys' - the response
// solution vectors and the alpha MO coefficients - so this runs with no vlx object in reach, and keeps working after
// one is torn down: {S, R, A}, R the occupied orbitals (attachment, detachment: rows past the rank zero) or twice that
// (difference: the attachment's, then the detachment's), weighted by the resident <path>/weight beside them (+1, and
// -1 for the difference's detachment rows). 'type' is baked in by the three thin wrappers below, one per path.
//
// A whole (unsliced) request builds every state one after another into 'dst'; slicing by state is how a caller avoids
// paying for states it does not need.
static size_t vlx_transition_factor_provide(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, vlx_transition_type_t type) {

	const md_attribute_t* sol   = md_attributes_find(table, MD_STR_LIT("vlx/rsp/solution_matrix"));
	const md_attribute_t* coeff = md_attributes_find(table, MD_STR_LIT("orbital/alpha/coefficient"));
	const md_attribute_t* core  = md_attributes_find(table, MD_STR_LIT("vlx/rsp/num_core"));
	const md_attribute_t* val   = md_attributes_find(table, MD_STR_LIT("vlx/rsp/num_valence"));
	const md_attribute_t* vir   = md_attributes_find(table, MD_STR_LIT("vlx/rsp/num_virtual"));
	if (!sol || !coeff || !core || !val || !vir) {
		MD_LOG_ERROR("'" MD_STR_FMT "' is missing the response data it reconstructs from", MD_STR_ARG(attr->path));
		return 0;
	}

	double num_core = 0.0, num_valence = 0.0, num_virtual = 0.0;
	md_attribute_extract_f64(&num_core,    1, table, core, md_attribute_slice_all(), md_unit_none());
	md_attribute_extract_f64(&num_valence, 1, table, val, md_attribute_slice_all(),  md_unit_none());
	md_attribute_extract_f64(&num_virtual, 1, table, vir, md_attribute_slice_all(),  md_unit_none());

	const size_t nocc       = num_core > 0.0 ? (size_t)num_core : (size_t)num_valence;
	const size_t nvir       = (size_t)num_virtual;
	const size_t num_states = sol->format.shape[0];
	const size_t vec_len    = sol->format.shape[1];
	const size_t num_ao     = coeff->format.shape[1];
	const size_t num_mo     = coeff->format.shape[0];

	// A provider that returns 0 is reported by the extract as "wrote 0 of N", which says nothing
	// about WHICH input was missing. Each of these is a distinct, actionable state, so each says so.
	if (nocc == 0 || nvir == 0 || num_ao == 0 || num_states == 0) {
		MD_LOG_ERROR("'" MD_STR_FMT "': %zu occupied, %zu virtual, %zu atomic orbitals, %zu states - none of these may be zero",
			MD_STR_ARG(attr->path), nocc, nvir, num_ao, num_states);
		return 0;
	}

	// The reconstruction reads coefficient rows 0 .. nocc + nvir, which are counts published
	// separately from the matrix: a file where they exceed its rows is a read past its end.
	if (nocc + nvir > num_mo) {
		MD_LOG_ERROR("'" MD_STR_FMT "': %zu occupied + %zu virtual orbitals, but '" MD_STR_FMT "' holds %zu",
			MD_STR_ARG(attr->path), nocc, nvir, MD_STR_ARG(coeff->path), num_mo);
		return 0;
	}

	// The destination is sized by the CALLER's slice, and this writes num_rows x num_ao per state. Nothing
	// upstream guarantees the two agree - the shape was published from the vlx object's coefficient
	// matrix while num_ao here comes off the published coefficient attribute -
	// so disagreeing is an overrun, not a wrong picture. Check before writing a single value.
	const size_t num_rows = type == VLX_TRANSITION_DIFFERENCE ? 2 * nocc : nocc;
	const size_t states_written = (slice && slice->num_idx > 0) ? 1 : num_states;
	const size_t needed = states_written * num_rows * num_ao;
	if (needed != cap) {
		MD_LOG_ERROR("'" MD_STR_FMT "': asked for %zu values, would write %zu (%zu state(s) x %zu factors x %zu atomic orbitals)",
			MD_STR_ARG(attr->path), cap, needed, states_written, num_rows, num_ao);
		return 0;
	}

	md_temp_scope_t temp = md_temp_begin();
	size_t result = 0;

	double* coeff_data = md_temp_alloc_array(temp, double, num_mo * num_ao);
	double* row        = md_temp_alloc_array(temp, double, vec_len);
	double* amp        = md_temp_alloc_array(temp, double, nocc * nvir);
	if (!coeff_data || !row || !amp) {
		MD_LOG_ERROR("'" MD_STR_FMT "': failed to allocate %zu doubles of scratch", MD_STR_ARG(attr->path), num_mo * num_ao + vec_len + nocc * nvir);
		goto done;
	}

	// Every step below gets its own report. An '&&' chain here costs nothing to write and tells a
	// reader of the log only that the provider produced nothing, which is exactly the position this
	// was debugged from - and there are five separate attributes it can be let down by.
	if (md_attribute_extract_f64(coeff_data, num_mo * num_ao, table, coeff, md_attribute_slice_all(), md_unit_none()) != num_mo * num_ao) {
		MD_LOG_ERROR("'" MD_STR_FMT "': could not read the %zu x %zu coefficients from '" MD_STR_FMT "'",
			MD_STR_ARG(attr->path), num_mo, num_ao, MD_STR_ARG(coeff->path));
		goto done;
	}

	for (size_t s = 0; s < states_written; ++s) {
		const uint32_t state_idx = (slice && slice->num_idx > 0) ? slice->idx[0] : (uint32_t)s;
		const md_attribute_slice_t row_slice = md_attribute_slice_1(state_idx);

		if (md_attribute_extract_f64(row, vec_len, table, sol, row_slice, md_unit_none()) != vec_len) {
			MD_LOG_ERROR("'" MD_STR_FMT "': could not read state %u's %zu element solution vector from '" MD_STR_FMT "' (%u x %u)",
				MD_STR_ARG(attr->path), state_idx, vec_len, MD_STR_ARG(sol->path), sol->format.shape[0], sol->format.shape[1]);
			goto done;
		}
		if (!vlx_state_amplitudes(amp, row, vec_len, nocc, nvir)) {
			MD_LOG_ERROR("'" MD_STR_FMT "': could not take state %u's amplitudes (%zu occupied x %zu virtual) from its solution vector",
				MD_STR_ARG(attr->path), state_idx, nocc, nvir);
			goto done;
		}
		double* out = (double*)dst + s * num_rows * num_ao;
		if (type != VLX_TRANSITION_DETACHMENT) vlx_attachment_factors(out, amp, nocc, nvir, coeff_data, num_ao);
		if (type != VLX_TRANSITION_ATTACHMENT) {
			vlx_detachment_factors(out + (type == VLX_TRANSITION_DIFFERENCE ? nocc * num_ao : 0), amp, nocc, nvir, coeff_data, num_ao);
		}
	}
	result = cap;

done:
	md_temp_end(temp);
	return result;
}


static size_t vlx_transition_attachment_factor_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)user_data;
	(void)io;
	return vlx_transition_factor_provide(dst, cap, table, attr, slice, VLX_TRANSITION_ATTACHMENT);
}

static size_t vlx_transition_detachment_factor_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)user_data;
	(void)io;
	return vlx_transition_factor_provide(dst, cap, table, attr, slice, VLX_TRANSITION_DETACHMENT);
}

static size_t vlx_transition_difference_factor_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)user_data;
	(void)io;
	return vlx_transition_factor_provide(dst, cap, table, attr, slice, VLX_TRANSITION_DIFFERENCE);
}

// ---------------------------------------------------------------------------
// READ FROM THE FILE ON DEMAND
//
// What is large in a file and looked at piecewise, if at all, is not held: it is published as a
// VIRTUAL attribute whose provider reads what is asked for from the file and keeps nothing in between.
// HDF5 is what makes that cheap. A dataset stored contiguously is one run of bytes at an offset the
// library will name, so the load takes only that offset - the dataset's metadata, never its values -
// and each read after it is a plain file read through md_attribute_io_read_at, with no HDF5 call and
// so no lock. A dataset stored any other way (chunked, compressed, filtered) is read through HDF5
// instead, under the shared lock.
//
// The file can change underneath: rerunning a calculation rewrites its .h5 in place, and an offset
// into the old layout would read whatever sits there now. So the file's size and last write time are
// kept beside the offset and checked on every read, and when either has moved the metadata is rebuilt -
// provided the file still holds the calculation that was loaded: the same nuclear charges, coordinates
// and basis set (vlx_h5_identity). One that does not is refused with a request to reload it. One that
// does is read as it now is, which may differ from the rest of the table, which is still the file as it
// was loaded; the log says so, and a reload makes them agree.
// ---------------------------------------------------------------------------

// The values, from the run of bytes at 'offset', as double. Read straight into 'out' when they are
// stored as native doubles already, which is what VeloxChem writes.
static bool vlx_read_raw(double* out, size_t count, const char* path, int64_t offset, vlx_raw_t raw, md_attribute_io_t* io) {
	const uint16_t probe = 1;
	const bool host_le = *(const uint8_t*)&probe == 1;
	const bool is_f64  = (raw == VLX_RAW_F64LE || raw == VLX_RAW_F64BE);
	const bool file_le = (raw == VLX_RAW_F64LE || raw == VLX_RAW_F32LE);
	const size_t elem  = is_f64 ? 8 : 4;
	const size_t bytes = count * elem;

	if (is_f64 && file_le == host_le) {
		return md_attribute_io_read_at(io, md_str_from_cstr(path), offset, out, bytes) == bytes;
	}

	md_temp_scope_t temp = md_temp_begin();
	uint8_t* buf = (uint8_t*)md_temp_alloc(temp, bytes);
	const bool ok = buf && md_attribute_io_read_at(io, md_str_from_cstr(path), offset, buf, bytes) == bytes;
	if (ok) {
		for (size_t i = 0; i < count; ++i) {
			uint8_t b[8];
			const uint8_t* p = buf + i * elem;
			for (size_t k = 0; k < elem; ++k) {
				b[k] = (file_le == host_le) ? p[k] : p[elem - 1 - k];
			}
			if (is_f64) {
				double v; md_memcpy(&v, b, 8); out[i] = v;
			} else {
				float v;  md_memcpy(&v, b, 4); out[i] = (double)v;
			}
		}
	}
	md_temp_end(temp);
	return ok;
}

// ---- The MO coefficients, read as they are asked for
//
// orbital/{alpha,beta}/coefficient {M,A}: virtual. The orbitals asked for are read from C_alpha / C_beta and
// converted to md_gto's Cartesian AOs as they are read (md_gto_sph_to_cart_orbitals, through the AO permutation), so
// no orbital is held: a protein's 9.6k AOs make all of them 740 MB, 100k AOs 80 GB, where a density takes the
// occupied fifth and a viewer a few. VeloxChem writes [AO][MO], so an orbital is a column of the file: one orbital is a
// read per AO, a run of them (md_attribute_slice_rows: this provider takes runs) the same reads of the run's stretch
// of each row - the occupied block of a density in one pass over the file - and all of them one read. An [MO][AO]
// dataset is one read for any run.

// The coefficients' provider state, owned by the attribute. Variable length: the AO permutation, the file and the
// dataset follow the struct.
typedef struct vlx_coeff_source_t {
	uint64_t       identity;    // vlx_h5_identity of the file as it was loaded
	md_file_time_t mtime;       // the file as it was when 'offset' was taken
	int64_t        size;
	int64_t        offset;      // first byte of the values, -1 to read through HDF5
	uint32_t       raw;         // vlx_raw_t: how the values at 'offset' are stored
	uint32_t       ao_major;    // the dataset is [num_sph][num_mo] (VeloxChem's), else [num_mo][num_sph]
	uint32_t       num_sph;     // the file's AOs: spherical, in VeloxChem's order
	uint32_t       num_mo;
	uint32_t       num_cart;    // published over md_gto's Cartesian AOs
	uint32_t       path_len;
	uint32_t       dataset_len;
	uint32_t       pad;
	// int remap[num_sph], then char path[path_len + 1], then char dataset[dataset_len + 1]
} vlx_coeff_source_t;

static inline size_t vlx_coeff_source_bytes(size_t num_sph, size_t path_len, size_t dataset_len) {
	return sizeof(vlx_coeff_source_t) + sizeof(int) * num_sph + path_len + 1 + dataset_len + 1;
}
static inline int* vlx_coeff_source_remap(vlx_coeff_source_t* src) {
	return (int*)(src + 1);
}
static inline char* vlx_coeff_source_path(vlx_coeff_source_t* src) {
	return (char*)(vlx_coeff_source_remap(src) + src->num_sph);
}
static inline char* vlx_coeff_source_dataset(vlx_coeff_source_t* src) {
	return vlx_coeff_source_path(src) + src->path_len + 1;
}

// The dataset is the orbitals the source describes: [num_sph][num_mo], or [num_mo][num_sph]. Called holding the HDF5 lock.
static bool vlx_coeff_dataset_fits(hid_t dset, const vlx_coeff_source_t* src) {
	hid_t space = H5Dget_space(dset);
	if (space == H5I_INVALID_HID) {
		return false;
	}
	hsize_t dims[2] = {0};
	const bool ok = H5Sget_simple_extent_ndims(space) == 2 && H5Sget_simple_extent_dims(space, dims, NULL) == 2 &&
		dims[0] == (src->ao_major ? src->num_sph : src->num_mo) && dims[1] == (src->ao_major ? src->num_mo : src->num_sph);
	H5Sclose(space);
	return ok;
}

// Takes the dataset's place in the file again, as the file is now. Called holding the HDF5 lock.
static bool vlx_coeff_source_rebuild(vlx_coeff_source_t* src, const md_file_info_t* info) {
	const char* path    = vlx_coeff_source_path(src);
	const char* dataset = vlx_coeff_source_dataset(src);
	hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file == H5I_INVALID_HID) {
		MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and can no longer be read as HDF5; reload it", path);
		return false;
	}
	bool ok = false;
	uint64_t identity = 0;
	if (!vlx_h5_identity(&identity, file) || identity != src->identity) {
		MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and no longer holds the same molecule and basis set; reload it to see its orbitals", path);
	} else {
		hid_t dset = h5_link_exists(file, dataset) ? H5Dopen(file, dataset, H5P_DEFAULT) : H5I_INVALID_HID;
		if (dset != H5I_INVALID_HID && vlx_coeff_dataset_fits(dset, src)) {
			int64_t offset = -1;
			src->raw    = (uint32_t)vlx_h5_raw_location(&offset, dset);
			src->offset = offset;
			src->mtime  = info->modified_time;
			src->size   = (int64_t)info->size;
			ok = true;
			MD_LOG_INFO("VeloxChem: '%s' has changed since it was loaded; '%s' is read from it as it is now, while the rest of what was loaded is not until it is reloaded", path, dataset);
		} else {
			MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and no longer holds '%s' as %u orbitals over %u AOs; reload it", path, dataset, src->num_mo, src->num_sph);
		}
		if (dset != H5I_INVALID_HID) H5Dclose(dset);
	}
	H5Fclose(file);
	return ok;
}

// Orbitals m0 .. m0 + n - 1 through HDF5, for a dataset that is not one run of bytes: into 'out' in the file's layout
// of the block, [num_sph][n] or [n][num_sph]
static bool vlx_coeff_source_read_hdf5(double* out, vlx_coeff_source_t* src, uint32_t m0, uint32_t n) {
	md_hdf5_lock_t lock = md_hdf5_lock();
	hid_t file  = H5Fopen(vlx_coeff_source_path(src), H5F_ACC_RDONLY, H5P_DEFAULT);
	hid_t dset  = (file != H5I_INVALID_HID && h5_link_exists(file, vlx_coeff_source_dataset(src))) ? H5Dopen(file, vlx_coeff_source_dataset(src), H5P_DEFAULT) : H5I_INVALID_HID;
	hid_t space = (dset != H5I_INVALID_HID && vlx_coeff_dataset_fits(dset, src)) ? H5Dget_space(dset) : H5I_INVALID_HID;
	bool ok = false;
	if (space != H5I_INVALID_HID) {
		const hsize_t start[2] = { src->ao_major ? 0 : m0, src->ao_major ? m0 : 0 };
		const hsize_t count[2] = { src->ao_major ? src->num_sph : n, src->ao_major ? n : src->num_sph };
		hid_t mem = H5Screate_simple(2, count, NULL);
		ok = mem != H5I_INVALID_HID && H5Sselect_hyperslab(space, H5S_SELECT_SET, start, NULL, count, NULL) >= 0 &&
			H5Dread(dset, H5T_NATIVE_DOUBLE, mem, space, H5P_DEFAULT, out) >= 0;
		if (mem != H5I_INVALID_HID) H5Sclose(mem);
		H5Sclose(space);
	}
	if (dset != H5I_INVALID_HID) H5Dclose(dset);
	if (file != H5I_INVALID_HID) H5Fclose(file);
	md_hdf5_unlock(lock);
	return ok;
}

// Orbitals of the coefficient matrix {M,A}: all of them, one, a run of them (slice count), or one element
static size_t vlx_coeff_provide(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	vlx_coeff_source_t* src = (vlx_coeff_source_t*)user_data;
	if (!src || !dst) {
		return 0;
	}
	const uint32_t nfix = slice ? slice->num_idx : 0;
	const uint32_t m0   = nfix > 0 ? slice->idx[0] : 0;
	const uint32_t n    = nfix == 0 ? src->num_mo : nfix == 1 ? md_attribute_slice_run(*slice) : 1;
	if (nfix > 2 || (size_t)m0 + n > src->num_mo || (nfix == 2 && slice->idx[1] >= src->num_cart)) {
		MD_LOG_ERROR("'" MD_STR_FMT "': slice out of range", MD_STR_ARG(attr->path));
		return 0;
	}
	const size_t expected = nfix == 2 ? 1 : (size_t)n * src->num_cart;
	if (cap != expected) {
		MD_LOG_ERROR("'" MD_STR_FMT "': asked for %zu values, the slice has %zu", MD_STR_ARG(attr->path), cap, expected);
		return 0;
	}

	const char* path = vlx_coeff_source_path(src);
	md_file_info_t info = {0};
	if (!md_file_info_extract_from_path(md_str_from_cstr(path), &info)) {
		MD_LOG_ERROR("VeloxChem: '%s', which '" MD_STR_FMT "' is read from, can no longer be found; reload it", path, MD_STR_ARG(attr->path));
		return 0;
	}
	// The offset is shared by every thread reading this attribute and a rebuild rewrites it, so it is taken - and
	// rebuilt when stale - holding the lock.
	md_hdf5_lock_t lock = md_hdf5_lock();
	const bool current = (info.modified_time == src->mtime && (int64_t)info.size == src->size) || vlx_coeff_source_rebuild(src, &info);
	const vlx_raw_t raw   = (vlx_raw_t)src->raw;
	const int64_t offset  = src->offset;
	md_hdf5_unlock(lock);
	if (!current) {
		return 0;
	}

	md_temp_scope_t temp = md_temp_begin();
	md_allocator_i* heap = md_get_heap_allocator();
	const size_t ns = src->num_sph;
	double* sph  = (double*)md_alloc(heap, sizeof(double) * ns * n);
	double* cart = nfix == 2 ? md_temp_alloc_array(temp, double, src->num_cart) : (double*)dst;
	md_gto_basis_t basis = {0};
	bool ok = sph && cart && md_gto_basis_extract_attributes(&basis, table, md_temp_allocator(temp)) &&
		md_gto_basis_num_sph_ao(&basis) == ns && md_gto_basis_num_ao(&basis) == src->num_cart;
	if (!ok) {
		MD_LOG_ERROR("'" MD_STR_FMT "': no room to read %u orbitals into, or no basis of %zu spherical AOs to convert them with",
			MD_STR_ARG(attr->path), n, ns);
	}
	if (ok && raw != VLX_RAW_NONE && offset >= 0) {
		// a plain read at a byte offset; through a context of the call's own where the caller gave none, so the file is
		// opened once for the reads of an orbital column, not once per AO
		md_attribute_io_t* own = io ? NULL : md_attribute_io_create(NULL, heap);
		md_attribute_io_t* rio = io ? io : own;
		const size_t elem = (raw == VLX_RAW_F64LE || raw == VLX_RAW_F64BE) ? 8 : 4;
		if (!src->ao_major) {
			ok = vlx_read_raw(sph, ns * n, path, offset + (int64_t)((size_t)m0 * ns * elem), raw, rio);
		} else if (n == src->num_mo) {
			ok = vlx_read_raw(sph, ns * n, path, offset, raw, rio);
		} else {
			for (size_t a = 0; ok && a < ns; ++a) {
				ok = vlx_read_raw(sph + a * n, n, path, offset + (int64_t)((a * src->num_mo + m0) * elem), raw, rio);
			}
		}
		if (own) md_attribute_io_destroy(own);
	} else if (ok) {
		ok = vlx_coeff_source_read_hdf5(sph, src, m0, n);
	}
	if (!ok) {
		MD_LOG_ERROR("VeloxChem: failed to read orbitals %u..%u from '%s' in '%s'", m0 + 1, m0 + n, vlx_coeff_source_dataset(src), path);
	} else {
		// the block in the file's layout: [num_sph][n] (AO major) or [n][num_sph]
		const size_t mo_stride = src->ao_major ? 1 : ns;
		const size_t ao_stride = src->ao_major ? n : 1;
		ok = md_gto_sph_to_cart_orbitals(cart, sph, mo_stride, ao_stride, vlx_coeff_source_remap(src), n, &basis, md_attribute_io_executor(io)) == n;
		if (!ok) MD_LOG_ERROR("'" MD_STR_FMT "': spherical to Cartesian conversion failed", MD_STR_ARG(attr->path));
	}
	if (ok && nfix == 2) {
		*(double*)dst = cart[slice->idx[1]];
	}
	if (sph) md_free(heap, sph, sizeof(double) * ns * n);
	md_temp_end(temp);
	return ok ? cap : 0;
}

// orbital/{alpha,beta}/coefficient as a virtual attribute over 'dataset' of the SCF group 'handle': [num_sph][num_mo]
// (ao_major) or [num_mo][num_sph] in the file, published {num_mo, n_cart}. MD_ATTRIBUTE_INVALID, with nothing
// published, when the file is not one the provider can read again.
static md_attribute_id_t vlx_coeff_publish(vlx_t* vlx, hid_t handle, const char* dataset, size_t num_sph, size_t num_mo, bool ao_major,
                                           size_t n_cart, md_str_t path, md_str_t label) {
	md_system_t* sys = vlx->sys;
	if (md_str_empty(vlx->filename) || !vlx->ao_remap || num_sph > UINT32_MAX || num_mo > UINT32_MAX || n_cart > UINT32_MAX) {
		return MD_ATTRIBUTE_INVALID;
	}
	hid_t dset = h5_link_exists(handle, dataset) ? H5Dopen(handle, dataset, H5P_DEFAULT) : H5I_INVALID_HID;
	if (dset == H5I_INVALID_HID) {
		return MD_ATTRIBUTE_INVALID;
	}
	char full[512];
	const ssize_t len = H5Iget_name(dset, full, sizeof(full));
	int64_t offset = -1;
	const vlx_raw_t raw = vlx_h5_raw_location(&offset, dset);
	H5Dclose(dset);
	if (len <= 0 || (size_t)len >= sizeof(full)) {
		return MD_ATTRIBUTE_INVALID;
	}

	const size_t bytes = vlx_coeff_source_bytes(num_sph, vlx->filename.len, (size_t)len);
	vlx_coeff_source_t* src = (vlx_coeff_source_t*)md_attributes_alloc_user_data(&sys->attributes, bytes);
	if (!src) {
		return MD_ATTRIBUTE_INVALID;
	}
	*src = (vlx_coeff_source_t){
		.identity    = vlx->identity,
		.mtime       = vlx->file_info.modified_time,
		.size        = (int64_t)vlx->file_info.size,
		.offset      = offset,
		.raw         = (uint32_t)raw,
		.ao_major    = ao_major ? 1u : 0u,
		.num_sph     = (uint32_t)num_sph,
		.num_mo      = (uint32_t)num_mo,
		.num_cart    = (uint32_t)n_cart,
		.path_len    = (uint32_t)vlx->filename.len,
		.dataset_len = (uint32_t)len,
	};
	md_memcpy(vlx_coeff_source_remap(src), vlx->ao_remap, sizeof(int) * num_sph);
	char* src_path = vlx_coeff_source_path(src);
	md_memcpy(src_path, vlx->filename.ptr, vlx->filename.len);
	src_path[vlx->filename.len] = '\0';
	md_memcpy(vlx_coeff_source_dataset(src), full, (size_t)len + 1);

	// f64 and not f32: md_gto takes AO coefficients as double to keep the QM code's precision at the boundary
	const md_attribute_format_t format = {
		.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 2, .shape = { (uint32_t)num_mo, (uint32_t)n_cart },
	};
	const md_attribute_virtual_t virt = { .provider = vlx_coeff_provide, .user_data = src, .user_data_size = bytes, .runs = true };
	const md_attribute_id_t id = md_qm_publish_virtual(sys, path, label, md_unit_none(), format, &virt);
	if (id == MD_ATTRIBUTE_INVALID) {
		md_free(sys->attributes.alloc, src, bytes);   // only a published attribute releases its user_data
	}
	return id;
}

// ---------------------------------------------------------------------------
// RESPONSE EIGENVECTORS AND NATURAL TRANSITION ORBITALS, ON DEMAND
//
// The response eigenvectors are states x occupied x virtual (x 2 with the de-excitation part) doubles,
// which for a large system is most of the file - hundreds of megabytes - and what is derived from them
// is worse to precompute: a state's natural transition orbitals are an eigendecomposition. None of it
// is needed to open the file, and a viewer looks at a handful of states, so none of it is done at load.
//
//   vlx/rsp/solution_matrix  virtual. Reads the states asked for from the file (vlx_rsp_source_t, READ
//                            FROM THE FILE ON DEMAND above): a plain read at a byte offset when the
//                            values are one run of IEEE floats, through HDF5 otherwise, with the check
//                            that the file has not changed since it was loaded.
//   vlx/rsp/nto/...          virtual. The first request for a state computes all three of its NTO
//                            quantities in one decomposition - weights, hole and particle orbitals -
//                            and keeps them (vlx_nto_cache_t, owned by the weights: every state when
//                            they fit in 256 MB, else as many as do), so the next request for that
//                            state, whichever of the three it is for, is a copy. A consumer that does
//                            not want to wait for it reads a state once on a worker thread first.
//
// The cost moves to the first look at a state: one read of its vector, a Gram matrix of min(o,v)^2 x
// max(o,v) and a dense symmetric eigensolve of min(o,v)^2. Asking for a whole attribute (no slice)
// still does every state; slice by state.
// ---------------------------------------------------------------------------

// The solution matrix's provider state, owned by the attribute. Variable length: the per state offsets
// and the file's path follow the struct.
typedef struct vlx_rsp_source_t {
	uint64_t       identity;   // vlx_h5_identity of the file as it was loaded
	md_file_time_t mtime;      // the file as it was when the offsets were taken
	int64_t        size;
	uint32_t       num_states; // rows: rsp/S1 .. rsp/S<num_states>, or the rows of rsp/full_solutions_matrix
	uint32_t       vec_len;
	uint32_t       raw;        // vlx_raw_t of every row, VLX_RAW_NONE: read through HDF5
	uint32_t       per_state;
	uint32_t       path_len;
	uint32_t       pad;
	// int64_t offset[num_states], then char path[path_len + 1]
} vlx_rsp_source_t;

static inline size_t vlx_rsp_source_bytes(size_t num_states, size_t path_len) {
	return sizeof(vlx_rsp_source_t) + sizeof(int64_t) * num_states + path_len + 1;
}
static inline int64_t* vlx_rsp_source_offsets(vlx_rsp_source_t* src) {
	return (int64_t*)(src + 1);
}
static inline char* vlx_rsp_source_path(vlx_rsp_source_t* src) {
	return (char*)(vlx_rsp_source_offsets(src) + src->num_states);
}

// Takes the rows' places in the file again, as the file is now. Called holding the HDF5 lock.
static bool vlx_rsp_source_rebuild(vlx_rsp_source_t* src, const md_file_info_t* info) {
	const char* path = vlx_rsp_source_path(src);
	hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file == H5I_INVALID_HID) {
		MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and can no longer be read as HDF5; reload it", path);
		return false;
	}
	bool ok = false;
	uint64_t identity = 0;
	if (!vlx_h5_identity(&identity, file) || identity != src->identity) {
		MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and no longer holds the same molecule and basis set; reload it to see its excited states", path);
	} else {
		hid_t rsp = h5_link_exists(file, "rsp") ? H5Gopen(file, "rsp", H5P_DEFAULT) : H5I_INVALID_HID;
		vlx_raw_t raw = VLX_RAW_NONE;
		if (rsp != H5I_INVALID_HID && vlx_rsp_locate_solutions(vlx_rsp_source_offsets(src), &raw, rsp, src->num_states, src->vec_len, src->per_state != 0)) {
			src->raw   = (uint32_t)raw;
			src->mtime = info->modified_time;
			src->size  = (int64_t)info->size;
			ok = true;
			MD_LOG_INFO("VeloxChem: '%s' has changed since it was loaded; its response vectors are read from it as it is now, while the rest of what was loaded is not until it is reloaded", path);
		} else {
			MD_LOG_ERROR("VeloxChem: '%s' has changed since it was loaded and no longer holds %u response vectors of %u values; reload it", path, src->num_states, src->vec_len);
		}
		if (rsp != H5I_INVALID_HID) H5Gclose(rsp);
	}
	H5Fclose(file);
	return ok;
}

// One row through HDF5: for a file whose rows are not single runs of bytes.
static bool vlx_rsp_source_read_hdf5(double* out, vlx_rsp_source_t* src, uint32_t state) {
	const hsize_t len = src->vec_len;
	md_hdf5_lock_t lock = md_hdf5_lock();
	hid_t file = H5Fopen(vlx_rsp_source_path(src), H5F_ACC_RDONLY, H5P_DEFAULT);
	bool ok = false;
	if (file != H5I_INVALID_HID) {
		char name[48];
		if (src->per_state) {
			md_snprintf(name, sizeof(name), "rsp/S%u", state + 1);
		} else {
			md_snprintf(name, sizeof(name), "rsp/full_solutions_matrix");
		}
		hid_t dset  = h5_link_exists(file, name) ? H5Dopen(file, name, H5P_DEFAULT) : H5I_INVALID_HID;
		hid_t space = dset != H5I_INVALID_HID ? H5Dget_space(dset) : H5I_INVALID_HID;
		if (space != H5I_INVALID_HID) {
			hsize_t dims[2] = { 0 };
			const int rank = H5Sget_simple_extent_dims(space, dims, NULL);
			if (src->per_state) {
				ok = rank == 1 && dims[0] == len && H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
			} else if (rank == 2 && dims[0] > state && dims[1] == len) {
				const hsize_t start[2] = { state, 0 }, count[2] = { 1, len };
				hid_t mem = H5Screate_simple(1, &len, NULL);
				ok = mem != H5I_INVALID_HID && H5Sselect_hyperslab(space, H5S_SELECT_SET, start, NULL, count, NULL) >= 0 &&
					H5Dread(dset, H5T_NATIVE_DOUBLE, mem, space, H5P_DEFAULT, out) >= 0;
				if (mem != H5I_INVALID_HID) H5Sclose(mem);
			}
			H5Sclose(space);
		}
		if (dset != H5I_INVALID_HID) H5Dclose(dset);
		H5Fclose(file);
	}
	md_hdf5_unlock(lock);
	return ok;
}

// Rows of the solution matrix, {rows, len}: whole, one row (slice by state) or one element.
static size_t vlx_rsp_solution_provide(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)table;
	vlx_rsp_source_t* src = (vlx_rsp_source_t*)user_data;
	if (!src || !dst) {
		return 0;
	}
	const size_t len  = src->vec_len;
	const uint32_t nfix = slice ? slice->num_idx : 0;
	const uint32_t first = nfix > 0 ? slice->idx[0] : 0;
	const size_t   rows  = nfix > 0 ? 1 : src->num_states;
	if (nfix > 2 || first >= src->num_states || (nfix == 2 && slice->idx[1] >= len)) {
		MD_LOG_ERROR("'" MD_STR_FMT "': slice out of range", MD_STR_ARG(attr->path));
		return 0;
	}
	const size_t expected = nfix == 2 ? 1 : rows * len;
	if (cap != expected) {
		MD_LOG_ERROR("'" MD_STR_FMT "': asked for %zu values, the slice has %zu", MD_STR_ARG(attr->path), cap, expected);
		return 0;
	}

	const char* path = vlx_rsp_source_path(src);
	md_file_info_t info = {0};
	if (!md_file_info_extract_from_path(md_str_from_cstr(path), &info)) {
		MD_LOG_ERROR("VeloxChem: '%s', which '" MD_STR_FMT "' is read from, can no longer be found; reload it", path, MD_STR_ARG(attr->path));
		return 0;
	}

	md_temp_scope_t temp = md_temp_begin();
	int64_t* offsets = md_temp_alloc_array(temp, int64_t, rows);
	double*  row     = nfix == 2 ? md_temp_alloc_array(temp, double, len) : NULL;

	// The offsets are shared by every thread reading this attribute and a rebuild rewrites them, so
	// they are taken - and rebuilt when stale - holding the lock.
	md_hdf5_lock_t lock = md_hdf5_lock();
	const bool current = (info.modified_time == src->mtime && (int64_t)info.size == src->size) || vlx_rsp_source_rebuild(src, &info);
	const vlx_raw_t raw = (vlx_raw_t)src->raw;
	if (current) {
		md_memcpy(offsets, vlx_rsp_source_offsets(src) + first, sizeof(int64_t) * rows);
	}
	md_hdf5_unlock(lock);

	bool ok = current;
	for (size_t r = 0; ok && r < rows; ++r) {
		double* out = row ? row : (double*)dst + r * len;
		const uint32_t state = first + (uint32_t)r;
		ok = (raw != VLX_RAW_NONE && offsets[r] >= 0) ? vlx_read_raw(out, len, path, offsets[r], raw, io) : vlx_rsp_source_read_hdf5(out, src, state);
		if (!ok) {
			MD_LOG_ERROR("VeloxChem: failed to read the response vector of state %u from '%s'", state + 1, path);
		}
	}
	if (ok && row) {
		*(double*)dst = row[slice->idx[1]];
	}
	md_temp_end(temp);
	return ok ? cap : 0;
}

static vlx_rsp_source_t* vlx_rsp_source_create(size_t* out_bytes, md_system_t* sys, const vlx_t* vlx) {
	const size_t rows = vlx->rsp.solution_matrix.size[0];
	const size_t len  = vlx->rsp.solution_matrix.size[1];
	if (rows == 0 || len == 0 || len > UINT32_MAX || !vlx->rsp.solution_offset || md_str_empty(vlx->filename)) {
		return NULL;
	}
	const size_t bytes = vlx_rsp_source_bytes(rows, vlx->filename.len);
	vlx_rsp_source_t* src = (vlx_rsp_source_t*)md_attributes_alloc_user_data(&sys->attributes, bytes);
	if (!src) {
		return NULL;
	}
	*src = (vlx_rsp_source_t){
		.identity   = vlx->identity,
		.mtime      = vlx->file_info.modified_time,
		.size       = (int64_t)vlx->file_info.size,
		.num_states = (uint32_t)rows,
		.vec_len    = (uint32_t)len,
		.raw        = (uint32_t)vlx->rsp.solution_raw,
		.per_state  = vlx->rsp.solution_per_state ? 1 : 0,
		.path_len   = (uint32_t)vlx->filename.len,
	};
	md_memcpy(vlx_rsp_source_offsets(src), vlx->rsp.solution_offset, sizeof(int64_t) * rows);
	char* path = vlx_rsp_source_path(src);
	md_memcpy(path, vlx->filename.ptr, vlx->filename.len);
	path[vlx->filename.len] = '\0';
	*out_bytes = bytes;
	return src;
}


// One state's natural transition orbitals, from attributes alone: the response vector X = Z - Y as an
// occupied x virtual matrix, its singular value decomposition X = sum_k sigma_k u_k v_k^T through the
// smaller of its two Gram matrices, and the singular vectors taken to the AO basis by the MO
// coefficients. Writes lambda[lmax] (sigma_k^2, largest first, zero padded), hole[lmax x A] and
// particle[lmax x A] (zero rows past the last pair); with num_ao 0, only the weights, which need no
// orbitals. The hole is sum_i u_ki C_i over the occupied
// orbitals, the particle sum_a v_ka C_{nocc + a} over the virtuals; a pair's sign is fixed by making
// the largest component of its smaller singular vector positive.
static bool vlx_nto_compute(double* lambda, double* hole, double* particle, size_t lmax, size_t num_ao, const md_system_t* sys, uint32_t state) {
	const md_attribute_t* sol   = md_attributes_find(&sys->attributes, MD_STR_LIT("vlx/rsp/solution_matrix"));
	const md_attribute_t* coeff = md_attributes_find(&sys->attributes, MD_STR_LIT("orbital/alpha/coefficient"));
	const md_attribute_t* core  = md_attributes_find(&sys->attributes, MD_STR_LIT("vlx/rsp/num_core"));
	const md_attribute_t* val   = md_attributes_find(&sys->attributes, MD_STR_LIT("vlx/rsp/num_valence"));
	const md_attribute_t* vir   = md_attributes_find(&sys->attributes, MD_STR_LIT("vlx/rsp/num_virtual"));
	if (!sol || !core || !val || !vir || sol->format.rank != 2 || (num_ao > 0 && (!coeff || coeff->format.rank != 2 || coeff->format.shape[1] != num_ao))) {
		MD_LOG_ERROR("Natural transition orbitals: the response data they are computed from is missing");
		return false;
	}
	double num_core = 0.0, num_valence = 0.0, num_virtual = 0.0;
	md_attribute_extract_f64(&num_core,    1, &sys->attributes, core, md_attribute_slice_all(), md_unit_none());
	md_attribute_extract_f64(&num_valence, 1, &sys->attributes, val,  md_attribute_slice_all(), md_unit_none());
	md_attribute_extract_f64(&num_virtual, 1, &sys->attributes, vir,  md_attribute_slice_all(), md_unit_none());
	const size_t nocc    = num_core > 0.0 ? (size_t)num_core : (size_t)num_valence;
	const size_t nvir    = (size_t)num_virtual;
	const size_t vec_len = sol->format.shape[1];
	const size_t num_mo  = num_ao > 0 ? coeff->format.shape[0] : nocc + nvir;
	const size_t amp     = nocc * nvir;
	if (nocc == 0 || nvir == 0 || nocc + nvir > num_mo || state >= sol->format.shape[0] || (vec_len != amp && vec_len != 2 * amp)) {
		MD_LOG_ERROR("Natural transition orbitals of state %u: %zu occupied x %zu virtual does not index a response vector of %zu over %zu orbitals",
			state + 1, nocc, nvir, vec_len, num_mo);
		return false;
	}

	md_memset(lambda,   0, sizeof(double) * lmax);
	md_memset(hole,     0, sizeof(double) * lmax * num_ao);
	md_memset(particle, 0, sizeof(double) * lmax * num_ao);

	// The singular value decomposition goes through the Gram matrix over the shorter side: R R^T, with R
	// the rows of X when there are no more occupied than virtual orbitals and of X^T otherwise. R is
	// copied out of the vector with its rows padded to a multiple of four and its columns to a multiple
	// of four, with zeros, for the Gram kernel below.
	const bool   left = nocc <= nvir;
	const size_t n    = left ? nocc : nvir;           // the Gram matrix's side, R's rows
	const size_t m    = left ? nvir : nocc;           // R's columns
	const size_t n4   = (n + 3) & ~(size_t)3;
	const size_t m4   = (m + 3) & ~(size_t)3;
	const size_t npairs = MD_MIN(lmax, n);

	md_temp_scope_t temp = md_temp_begin();
	bool ok = false;
	double* x    = md_temp_alloc_array(temp, double, vec_len);
	double* R    = md_temp_alloc_array(temp, double, n4 * m4);
	double* gram = md_temp_alloc_array(temp, double, n4 * n4);
	double* d    = md_temp_alloc_array(temp, double, n);
	double* sv   = md_temp_alloc_array(temp, double, npairs * n);  // the shorter side's singular vectors
	double* lv   = md_temp_alloc_array(temp, double, npairs * m);  // the longer side's
	if (!x || !R || !gram || !d || !sv || !lv) {
		MD_LOG_ERROR("Natural transition orbitals of state %u: out of memory", state + 1);
		goto done;
	}
	if (md_attribute_extract_f64(x, vec_len, &sys->attributes, sol, md_attribute_slice_1(state), md_unit_none()) != vec_len) {
		MD_LOG_ERROR("Natural transition orbitals of state %u: could not read the response vector", state + 1);
		goto done;
	}

	// R from X = Z - Y, X[i][a] = x[i * nvir + a]
	md_memset(R, 0, sizeof(double) * n4 * m4);
	const double* y = vec_len == 2 * amp ? x + amp : NULL;
	if (left) {
		for (size_t i = 0; i < nocc; ++i) {
			double* r = R + i * m4;
			const double* xi = x + i * nvir;
			if (y) {
				const double* yi = y + i * nvir;
				for (size_t a = 0; a < nvir; ++a) r[a] = xi[a] - yi[a];
			} else {
				md_memcpy(r, xi, sizeof(double) * nvir);
			}
		}
	} else {
		for (size_t i = 0; i < nocc; ++i) {
			const double* xi = x + i * nvir;
			const double* yi = y ? y + i * nvir : NULL;
			for (size_t a = 0; a < nvir; ++a) R[a * m4 + i] = yi ? xi[a] - yi[a] : xi[a];
		}
	}

	// G = R R^T, the upper triangle, by 4 x 4 tiles of G whose sixteen sums run four lanes wide - which
	// a compiler turns into vector registers, sixteen of them, fed by eight loads per four columns -
	// over columns in blocks small enough that a block of every row stays in cache.
	md_memset(gram, 0, sizeof(double) * n4 * n4);
	enum { NTO_KC = 256 };
	for (size_t c0 = 0; c0 < m4; c0 += NTO_KC) {
		const size_t c1 = MD_MIN(m4, c0 + NTO_KC);
		for (size_t i0 = 0; i0 < n4; i0 += 4) {
			const double* ri = R + i0 * m4;
			for (size_t j0 = i0; j0 < n4; j0 += 4) {
				const double* rj = R + j0 * m4;
				double acc[4][4][4] = {{{0}}};
				for (size_t c = c0; c < c1; c += 4) {
					for (int p = 0; p < 4; ++p) {
						for (int q = 0; q < 4; ++q) {
							for (int l = 0; l < 4; ++l) {
								acc[p][q][l] += ri[p * m4 + c + l] * rj[q * m4 + c + l];
							}
						}
					}
				}
				for (int p = 0; p < 4; ++p) {
					for (int q = 0; q < 4; ++q) {
						gram[(i0 + p) * n4 + j0 + q] += (acc[p][q][0] + acc[p][q][1]) + (acc[p][q][2] + acc[p][q][3]);
					}
				}
			}
		}
	}
	// the n x n matrix the eigensolver takes: mirrored, then moved forward out of its padded rows, which
	// never writes past what is still to be read
	for (size_t i = 0; i < n; ++i) {
		for (size_t j = 0; j < i; ++j) gram[i * n4 + j] = gram[j * n4 + i];
	}
	for (size_t i = 1; i < n; ++i) {
		for (size_t j = 0; j < n; ++j) gram[i * n + j] = gram[i * n4 + j];
	}

	if (!md_linalg_sym_eigen(gram, d, n, NULL)) {
		MD_LOG_ERROR("Natural transition orbitals of state %u: the eigensolver did not converge", state + 1);
		goto done;
	}

	// The pairs, largest first: the shorter side's singular vector is the eigenvector, the longer side's
	// R^T s / sigma, which is what normalising it does. A pair's sign is fixed by making the largest
	// component of the shorter side's vector positive.
	size_t count = 0;
	for (; count < npairs; ++count) {
		const double lam = d[n - 1 - count];
		if (!(lam >= VLX_NTO_EIGENVALUE_EPSILON)) break;
		lambda[count] = lam;
		double* s = sv + count * n;
		md_memcpy(s, gram + (n - 1 - count) * n, sizeof(double) * n);
		size_t imax = 0;
		for (size_t i = 1; i < n; ++i) if (fabs(s[i]) > fabs(s[imax])) imax = i;
		if (s[imax] < 0.0) for (size_t i = 0; i < n; ++i) s[i] = -s[i];
	}
	if (num_ao == 0 || count == 0) {
		ok = true;
		goto done;
	}

	// every pair's longer vector in one pass over R
	md_memset(lv, 0, sizeof(double) * count * m);
	for (size_t r = 0; r < n; ++r) {
		const double* row = R + r * m4;
		for (size_t k = 0; k < count; ++k) {
			const double w = sv[k * n + r];
			double* v = lv + k * m;
			for (size_t c = 0; c < m; ++c) v[c] += w * row[c];
		}
	}
	for (size_t k = 0; k < count; ++k) vlx_normalize(lv + k * m, m);

	// To the AO basis: hole_k = sum_i u_ki C_i, particle_k = sum_a v_ka C_(nocc + a). Each MO row is
	// read once for every pair, over blocks of AOs that keep every pair's block of output in cache.
	{
		double* C = md_temp_alloc_array(temp, double, num_mo * num_ao);
		if (!C || md_attribute_extract_f64(C, num_mo * num_ao, &sys->attributes, coeff, md_attribute_slice_all(), md_unit_none()) != num_mo * num_ao) {
			MD_LOG_ERROR("Natural transition orbitals of state %u: could not read the orbitals", state + 1);
			goto done;
		}
		const double* u = left ? sv : lv;   // over the occupied, stride nocc
		const double* v = left ? lv : sv;   // over the virtuals, stride nvir
		enum { NTO_AOB = 512 };
		for (size_t a0 = 0; a0 < num_ao; a0 += NTO_AOB) {
			const size_t na = MD_MIN((size_t)NTO_AOB, num_ao - a0);
			for (size_t i = 0; i < nocc; ++i) {
				const double* c = C + i * num_ao + a0;
				for (size_t k = 0; k < count; ++k) {
					const double w = u[k * nocc + i];
					double* h = hole + k * num_ao + a0;
					for (size_t t = 0; t < na; ++t) h[t] += w * c[t];
				}
			}
			for (size_t a = 0; a < nvir; ++a) {
				const double* c = C + (nocc + a) * num_ao + a0;
				for (size_t k = 0; k < count; ++k) {
					const double w = v[k * nvir + a];
					double* p = particle + k * num_ao + a0;
					for (size_t t = 0; t < na; ++t) p[t] += w * c[t];
				}
			}
		}
	}
	ok = true;

done:
	md_temp_end(temp);
	return ok;
}

// The states' NTOs once computed, owned by vlx/rsp/nto/lambda and read by all three NTO providers. Every
// state has a slot when they fit in VLX_NTO_CACHE_BUDGET - which is no more than the resident attributes
// held before they were computed on demand - so a state computed once (by a consumer warming it on a worker
// thread, say) stays; past that, as many slots as fit, at least VLX_NTO_CACHE_MIN_SLOTS, the least recently
// used given up. Variable length: int32_t state[num_slots] (-1: empty), uint32_t used[num_slots], then per
// slot lambda[lmax], hole[lmax x A] and particle[lmax x A].
#define VLX_NTO_CACHE_BUDGET    (256ull << 20)
#define VLX_NTO_CACHE_MIN_SLOTS 4
typedef struct vlx_nto_cache_t {
	const md_system_t* sys;      // borrowed: a provider never outlives its system
	uint32_t num_states;
	uint32_t lmax;
	uint32_t num_ao;
	uint32_t clock;
	uint32_t num_slots;
	uint32_t pad;
} vlx_nto_cache_t;

typedef enum { VLX_NTO_LAMBDA = 0, VLX_NTO_HOLE = 1, VLX_NTO_PARTICLE = 2 } vlx_nto_part_t;

static inline size_t vlx_nto_cache_slot_doubles(const vlx_nto_cache_t* c) {
	return (size_t)c->lmax * (1 + 2 * (size_t)c->num_ao);
}
static inline size_t vlx_nto_cache_num_slots(size_t num_states, size_t lmax, size_t num_ao) {
	const size_t slot  = sizeof(double) * lmax * (1 + 2 * num_ao);
	const size_t fit   = slot > 0 ? (size_t)(VLX_NTO_CACHE_BUDGET / slot) : num_states;
	return MD_MIN(num_states, MD_MAX(fit, (size_t)VLX_NTO_CACHE_MIN_SLOTS));
}
static inline size_t vlx_nto_cache_bytes(size_t num_slots, size_t lmax, size_t num_ao) {
	return sizeof(vlx_nto_cache_t) + (sizeof(int32_t) + sizeof(uint32_t)) * num_slots + sizeof(double) * num_slots * lmax * (1 + 2 * num_ao);
}
static inline int32_t* vlx_nto_cache_state(vlx_nto_cache_t* c) {
	return (int32_t*)(c + 1);
}
static inline uint32_t* vlx_nto_cache_used(vlx_nto_cache_t* c) {
	return (uint32_t*)(vlx_nto_cache_state(c) + c->num_slots);
}
static inline double* vlx_nto_cache_part(vlx_nto_cache_t* c, size_t slot, vlx_nto_part_t part) {
	double* base = (double*)(vlx_nto_cache_used(c) + c->num_slots) + slot * vlx_nto_cache_slot_doubles(c);
	return part == VLX_NTO_LAMBDA ? base : base + c->lmax + (part == VLX_NTO_PARTICLE ? (size_t)c->lmax * c->num_ao : 0);
}

// Copies values [offset, offset + count) of one state's 'part' into 'out', computing the state's NTOs
// first when they are not in the cache. The bookkeeping and the copies are made holding the HDF5 lock -
// a short hold, and the one lock every reader of this file already shares - and the computation without
// it, since it reads the file through it. Two threads asking for the same new state both compute it.
static bool vlx_nto_cache_fetch(double* out, vlx_nto_cache_t* c, uint32_t state, vlx_nto_part_t part, size_t offset, size_t count) {
	int32_t*  slot_state = vlx_nto_cache_state(c);
	uint32_t* slot_used  = vlx_nto_cache_used(c);
	md_hdf5_lock_t lock = md_hdf5_lock();
	for (size_t s = 0; s < c->num_slots; ++s) {
		if (slot_state[s] == (int32_t)state) {
			slot_used[s] = ++c->clock;
			md_memcpy(out, vlx_nto_cache_part(c, s, part) + offset, sizeof(double) * count);
			md_hdf5_unlock(lock);
			return true;
		}
	}
	md_hdf5_unlock(lock);

	const size_t lmax = c->lmax, num_ao = c->num_ao;
	md_temp_scope_t temp = md_temp_begin();
	double* buf = md_temp_alloc_array(temp, double, lmax * (1 + 2 * num_ao));
	bool ok = buf && vlx_nto_compute(buf, buf + lmax, buf + lmax + lmax * num_ao, lmax, num_ao, c->sys, state);
	if (ok) {
		lock = md_hdf5_lock();
		// the state's own slot if another thread got there first, else an empty one, else the oldest
		size_t slot = 0;
		bool found = false;
		for (size_t s = 0; s < c->num_slots && !found; ++s) {
			if (slot_state[s] == (int32_t)state) { slot = s; found = true; }
		}
		for (size_t s = 0; s < c->num_slots && !found; ++s) {
			if (slot_state[s] < 0) { slot = s; break; }
			if (slot_used[s] < slot_used[slot]) slot = s;
		}
		slot_state[slot] = (int32_t)state;
		slot_used[slot]  = ++c->clock;
		md_memcpy(vlx_nto_cache_part(c, slot, VLX_NTO_LAMBDA), buf, sizeof(double) * vlx_nto_cache_slot_doubles(c));
		md_memcpy(out, vlx_nto_cache_part(c, slot, part) + offset, sizeof(double) * count);
		md_hdf5_unlock(lock);
	}
	md_temp_end(temp);
	return ok;
}

// Whole, by state, or by state and pair (and AO, for the orbitals): the slice's leading index is the
// state, the rest an offset into that state's plane.
static size_t vlx_nto_provide(void* dst, size_t cap, const md_attribute_t* attr, const md_attribute_slice_t* slice, vlx_nto_cache_t* c, vlx_nto_part_t part) {
	if (!c || !dst) {
		return 0;
	}
	const size_t plane = part == VLX_NTO_LAMBDA ? c->lmax : (size_t)c->lmax * c->num_ao;
	const uint32_t nfix = slice ? slice->num_idx : 0;
	if (nfix == 0) {
		if (cap != c->num_states * plane) {
			MD_LOG_ERROR("'" MD_STR_FMT "': asked for %zu values, it has %zu", MD_STR_ARG(attr->path), cap, c->num_states * plane);
			return 0;
		}
		for (uint32_t s = 0; s < c->num_states; ++s) {
			if (!vlx_nto_cache_fetch((double*)dst + s * plane, c, s, part, 0, plane)) return 0;
		}
		return cap;
	}
	const uint32_t state = slice->idx[0];
	size_t offset = 0, stride = plane;
	bool in_range = state < c->num_states && nfix <= attr->format.rank;
	for (uint32_t k = 1; in_range && k < nfix; ++k) {
		const uint32_t extent = attr->format.shape[k];
		in_range = slice->idx[k] < extent;
		stride /= extent;
		offset += (size_t)slice->idx[k] * stride;
	}
	if (!in_range || cap != stride) {
		MD_LOG_ERROR("'" MD_STR_FMT "': slice out of range, or asked for %zu values where it has %zu", MD_STR_ARG(attr->path), cap, stride);
		return 0;
	}
	return vlx_nto_cache_fetch((double*)dst, c, state, part, offset, cap) ? cap : 0;
}

static size_t vlx_nto_lambda_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)table;
	(void)user_data;
	(void)io;
	return vlx_nto_provide(dst, cap, attr, slice, (vlx_nto_cache_t*)user_data, VLX_NTO_LAMBDA);
}

// The orbitals' providers find the cache through the weights, which own it.
static vlx_nto_cache_t* vlx_nto_cache_of(const md_attributes_t* table) {
	const md_attribute_t* lambda = md_attributes_find(table, MD_STR_LIT("vlx/rsp/nto/lambda"));
	if (!lambda || lambda->virt.provider != vlx_nto_lambda_provider) {
		MD_LOG_ERROR("Natural transition orbitals: 'vlx/rsp/nto/lambda', which holds them, is missing");
		return NULL;
	}
	return (vlx_nto_cache_t*)lambda->virt.user_data;
}

static size_t vlx_nto_hole_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)user_data;
	(void)io;
	return vlx_nto_provide(dst, cap, attr, slice, vlx_nto_cache_of(table), VLX_NTO_HOLE);
}

static size_t vlx_nto_particle_provider(void* dst, size_t cap, const md_attributes_t* table, const md_attribute_t* attr, const md_attribute_slice_t* slice, void* user_data, md_attribute_io_t* io) {
	(void)user_data;
	(void)io;
	return vlx_nto_provide(dst, cap, attr, slice, vlx_nto_cache_of(table), VLX_NTO_PARTICLE);
}

void vlx_publish_whole_file_attributes(md_system_t* sys, const vlx_t* vlx) {
	MD_ASSERT(sys);

	if (!vlx) {
		return;
	}
	if (!sys->attributes.alloc) {
		MD_LOG_ERROR("Attribute table allocator not set; the system has not been initialised");
		return;
	}

	const md_unit_t hartree  = md_unit_hartree();
	const md_unit_t e_bohr   = md_unit_elementary_charge_bohr();
	const md_unit_t bohr_magneton = md_unit_bohr_magneton();
	const md_unit_t bohr_velocity = md_unit_bohr_velocity();

	// A label is only carried where the leaf cannot spell it: a consumer prettifies the last path
	// segment when there is none, so "gradient_norm" needs no help and "ir_intensity" does.

	// ---- SCF: one value per molecular orbital, per spin. Sibling paths rather than one {2,M}
	// attribute, because a beta set is either present or absent and never an index to loop over.
	const size_t num_mos = vlx_scf_number_of_molecular_orbitals(vlx);
	const double* alpha_energy_data = vlx_scf_mo_energy(vlx, VLX_SPIN_ALPHA);
	const double* beta_energy_data  = vlx_scf_mo_energy(vlx, VLX_SPIN_BETA);
	const double* alpha_occ_data    = vlx_scf_mo_occupancy(vlx, VLX_SPIN_ALPHA);
	const double* beta_occ_data     = vlx_scf_mo_occupancy(vlx, VLX_SPIN_BETA);

	const md_attribute_id_t alpha_energy = md_qm_publish_series(sys, MD_STR_LIT("vlx/scf/orbital/alpha/energy"),     MD_STR_LIT("Energy"),		hartree,        alpha_energy_data,	num_mos);
	const md_attribute_id_t alpha_occ    = md_qm_publish_series(sys, MD_STR_LIT("vlx/scf/orbital/alpha/occupation"), MD_STR_LIT("Occupation"), md_unit_none(), alpha_occ_data,		num_mos);

	// A restricted calculation has one set of orbitals; beta is a second name for it, not a second
	// copy. The open shell case shares the energies and not the occupations, and falls out of the
	// same pointer test without being special cased.
	const md_attribute_id_t beta_energy  = md_qm_publish_or_alias(sys, alpha_energy, MD_STR_LIT("vlx/scf/orbital/beta/energy"),      MD_STR_LIT("Energy"),		hartree,        alpha_energy_data, beta_energy_data, num_mos);
	const md_attribute_id_t beta_occ     = md_qm_publish_or_alias(sys, alpha_occ,    MD_STR_LIT("vlx/scf/orbital/beta/occupation"),  MD_STR_LIT("Occupation"), md_unit_none(), alpha_occ_data,    beta_occ_data,    num_mos);

	// An orbital's coefficients and density are already published under the neutral orbital/ tree,
	// because md_gto_basis_t is mdlib's representation and not this program's. Its energy and
	// occupation are the same objects described the same way by every QM code, so leaving them
	// only under vlx/ splits one set of orbitals across two namespaces.
	//
	// Aliasing rather than moving them: a consumer already reading the vlx/ path keeps working,
	// and one written against the neutral name works too. That is the whole reason a second name
	// is cheaper than a rename.
	md_qm_alias(sys, alpha_energy, MD_STR_LIT("orbital/alpha/energy"));
	md_qm_alias(sys, alpha_occ,    MD_STR_LIT("orbital/alpha/occupation"));
	md_qm_alias(sys, beta_energy,  MD_STR_LIT("orbital/beta/energy"));
	md_qm_alias(sys, beta_occ,     MD_STR_LIT("orbital/beta/occupation"));

	// ---- The GTO basis and the MO coefficients: everything an evaluator needs to turn an orbital
	// into samples on a grid, with no reader in the loop.
	//
	// These land on FORMAT NEUTRAL paths, unlike the vlx/ tree above, because they are not this
	// program's output: md_gto_basis_t is mdlib's own normalised Cartesian representation, and
	// vlx_gto_basis_extract is the conversion into it. Another QM reader fills the same paths
	// with the same meaning, which is the test a path has to pass to lose its prefix.
	//
	// The shell list is published as four columns rather than as md_gto_shell_t records. A record
	// in the table would be a struct layout contract, additive changes to it would silently
	// invalidate anything stored, and nothing here would be self describing. The price is one
	// interleave in md_gto_basis_extract_attributes, paid when a consumer builds a basis rather
	// than per evaluation.
	{
		md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
		md_gto_basis_t basis = {0};

		if (vlx_gto_basis_extract(&basis, vlx, md_temp_allocator(temp))) {
			md_qm_publish_basis(sys, &basis);

			// The AO overlap S, {A,A} and symmetric. It belongs to the BASIS and not to a spin
			// channel: both channels and every density in this table are expressed against this
			// one metric, so basis/ and not orbital/ - and it is published with the basis, not with
			// the orbitals. A file without an SCF block still has density properties expressed
			// against it.
			//
			// INTEGRATED from the basis just published, not converted from the file's own S. The
			// conversion this used to do applied md_gto_sph_to_cart_matrix, which computes
			// T^T M T - correct for a DENSITY, which is built from coefficients, and wrong for an
			// overlap, which is built from the basis functions themselves. The result looked
			// entirely plausible and was not: on test_data/vlx/h2o.h5 it gave tr(D S) = 10.72
			// electrons for a ten electron molecule, and a C S C^T off the identity by 411. Nor is
			// there a different conversion that would work - S_sph = T S_cart T^T is not
			// invertible - so the Cartesian overlap is computed from the basis instead. See
			// md_qm_publish_overlap.
			md_qm_publish_overlap(sys);


			// The MO coefficients, [M][A] over this basis, were published as they were read
			// (vlx_read_orbitals): the conversion wrote them straight into the table, so there is no
			// second copy to publish here. The coefficients were checked against the same basis set
			// then, so disagreeing here is a bug in this file rather than in the data.
			const size_t num_ao       = md_gto_basis_num_ao(&basis);
			const size_t coeff_num_ao = number_of_atomic_orbitals(&vlx->scf.alpha);
			// The ground state densities are not published: a consumer makes one from these orbitals and
			// their occupations (md_qm_density_factors, as tiles md_gto_dmat).
			if (num_ao > 0 && num_mos > 0 && coeff_num_ao != num_ao) {
				MD_LOG_ERROR("MO coefficients span %zu AOs but the basis has %zu", coeff_num_ao, num_ao);
			}
		}

		md_temp_end(temp);
	}

	// The number of EXCITED STATES, which only a linear response resolves.
	const size_t num_states = vlx_rsp_number_of_excited_states(vlx);

	// ---- RSP: the solution vectors and the occupied/virtual split they are indexed by. Not meant for
	// direct consumption - a consumer wants the reconstructed density or the NTOs, not the eigenvector
	// they came from - they are what the transition densities and the NTOs below are computed from, with
	// no 'vlx' object in reach. Virtual: read from the file a state at a time (vlx_rsp_source_t).
	bool have_solutions = false;
	if (vlx->rsp.solution_matrix.size[0] > 0 && num_states > 0) {
		size_t bytes = 0;
		vlx_rsp_source_t* src = vlx_rsp_source_create(&bytes, sys, vlx);
		if (src) {
			const md_attribute_format_t format = {
				.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 2,
				.shape = { src->num_states, src->vec_len },
			};
			const md_attribute_virtual_t virt = { .provider = vlx_rsp_solution_provide, .user_data = src, .user_data_size = bytes };
			if (md_qm_publish_virtual(sys, MD_STR_LIT("vlx/rsp/solution_matrix"), (md_str_t){0}, md_unit_none(), format, &virt) == MD_ATTRIBUTE_INVALID) {
				md_free(sys->attributes.alloc, src, bytes); // only a published attribute releases its user_data
			} else {
				have_solutions = true;
			}
		}
	}
	if (have_solutions) {
		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/rsp/num_core"),    (md_str_t){0}, md_unit_none(), (double)vlx->rsp.num_core);
		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/rsp/num_valence"), (md_str_t){0}, md_unit_none(), (double)vlx->rsp.num_valence);
		md_qm_publish_scalar(sys, MD_STR_LIT("vlx/rsp/num_virtual"), (md_str_t){0}, md_unit_none(), (double)vlx->rsp.num_virtual);

		// Each excited state's attachment, detachment and difference density as its factors (vlx_transition_factor_provide):
		// <path>/factor {S,R,A}, virtual, computed on demand from the solution vectors and MO coefficients above (slice by
		// state for one state's, or take the whole thing and pay for every state), and <path>/weight {S,R}, resident; what
		// md_qm_density_factors reads. No density matrix: the densities are sums of squares of these.
		// The AO axis of the MO COEFFICIENTS, deliberately, and not the basis set's: these are
		// made from the coefficients, so they share their axis - and there is nothing to
		// make them from when a file carries response data without orbitals.
		const size_t num_ao = number_of_atomic_orbitals(&vlx->scf.alpha);
		const size_t nocc = vlx->rsp.num_core > 0 ? (size_t)vlx->rsp.num_core : (size_t)vlx->rsp.num_valence;
		if (num_ao > 0 && nocc > 0) {
			static const char* names[3]  = { "attachment", "detachment", "difference" };
			static const char* labels[3] = { "Attachment Density", "Detachment Density", "Difference Density" };
			const md_attribute_provider_fn providers[3] = {
				vlx_transition_attachment_factor_provider, vlx_transition_detachment_factor_provider, vlx_transition_difference_factor_provider,
			};
			md_temp_scope_t temp = md_temp_begin();
			double* w = md_temp_alloc_array(temp, double, num_states * 2 * nocc);
			for (int k = 0; k < 3 && w; ++k) {
				const size_t R = k == 2 ? 2 * nocc : nocc;
				for (size_t st = 0; st < num_states; ++st) {
					for (size_t r = 0; r < R; ++r) w[st * R + r] = (k == 2 && r >= nocc) ? -1.0 : 1.0;
				}
				char path[96];
				const md_attribute_format_t factor_format = {
					.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 3,
					.shape = { (uint32_t)num_states, (uint32_t)R, (uint32_t)num_ao },
				};
				const md_attribute_virtual_t virt = { .provider = providers[k] };
				md_snprintf(path, sizeof(path), "vlx/rsp/transition_density/%s/factor", names[k]);
				md_qm_publish_virtual(sys, md_str_from_cstr(path), md_str_from_cstr(labels[k]), md_unit_none(), factor_format, &virt);
				md_snprintf(path, sizeof(path), "vlx/rsp/transition_density/%s/weight", names[k]);
				md_qm_publish_matrix(sys, md_str_from_cstr(path), (md_str_t){0}, md_unit_none(), w, num_states, R);
			}
			md_temp_end(temp);
		}
	}

	// ---- Natural transition orbitals: the weights {S,Lmax} and the hole and particle orbitals
	// {S,Lmax,A}, computed a state at a time when asked for (vlx_nto_cache_t). Lmax is the most pairs a
	// state can have, min(occupied, virtual), capped at VLX_NTO_MAX_LAMBDAS; a state's row is zero past
	// its last pair. Zero is the honest pad: a lambda IS a weight, an absent pair carries none, and a
	// consumer that stops at a cutoff stops in the same place. The orbitals' AO axis is the MO
	// coefficients', which they are built from; without orbitals there are only the weights, which need
	// nothing but the response vectors.
	if (have_solutions && vlx_rsp_has_nto(vlx)) {
		const size_t nocc   = vlx->rsp.num_core > 0 ? (size_t)vlx->rsp.num_core : (size_t)vlx->rsp.num_valence;
		const size_t nvir   = (size_t)vlx->rsp.num_virtual;
		const size_t lmax   = MD_MIN((size_t)VLX_NTO_MAX_LAMBDAS, MD_MIN(nocc, nvir));
		const size_t num_ao = number_of_atomic_orbitals(&vlx->scf.alpha);
		const size_t slots  = vlx_nto_cache_num_slots(num_states, lmax, num_ao);
		const size_t bytes  = vlx_nto_cache_bytes(slots, lmax, num_ao);
		vlx_nto_cache_t* cache = lmax > 0 ? (vlx_nto_cache_t*)md_attributes_alloc_user_data(&sys->attributes, bytes) : NULL;
		if (cache) {
			*cache = (vlx_nto_cache_t){ .sys = sys, .num_states = (uint32_t)num_states, .lmax = (uint32_t)lmax, .num_ao = (uint32_t)num_ao, .num_slots = (uint32_t)slots };
			for (size_t k = 0; k < slots; ++k) {
				vlx_nto_cache_state(cache)[k] = -1;
				vlx_nto_cache_used(cache)[k]  = 0;
			}

			const md_attribute_format_t lambda_format = {
				.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 2,
				.shape = { (uint32_t)num_states, (uint32_t)lmax },
			};
			const md_attribute_virtual_t lambda_virt = { .provider = vlx_nto_lambda_provider, .user_data = cache, .user_data_size = bytes };
			if (md_qm_publish_virtual(sys, MD_STR_LIT("vlx/rsp/nto/lambda"), MD_STR_LIT("NTO Weight"), md_unit_none(), lambda_format, &lambda_virt) == MD_ATTRIBUTE_INVALID) {
				md_free(sys->attributes.alloc, cache, bytes);
			} else if (num_ao > 0) {
				const md_attribute_format_t format = {
					.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 3,
					.shape = { (uint32_t)num_states, (uint32_t)lmax, (uint32_t)num_ao },
				};
				const md_attribute_virtual_t particle_virt = { .provider = vlx_nto_particle_provider };
				const md_attribute_virtual_t hole_virt     = { .provider = vlx_nto_hole_provider };
				md_qm_publish_virtual(sys, MD_STR_LIT("vlx/rsp/nto/particle/coefficient"), MD_STR_LIT("Particle"), md_unit_none(), format, &particle_virt);
				md_qm_publish_virtual(sys, MD_STR_LIT("vlx/rsp/nto/hole/coefficient"),     MD_STR_LIT("Hole"),     md_unit_none(), format, &hole_virt);
			}
		}
	}

	// ---- Dipole groups. Every vector gets an origin beside it in the SAME shape, because a dipole
	// has no index space of its own to anchor it - see the ANCHORING note in md_system.h. Publishing
	// a vector without its origin would leave a group nothing can draw, so all of this is skipped
	// together when the centre of charge cannot be computed.
	md_double3_t origin = {0, 0, 0};
	if (vlx_centre_of_charge(&origin, vlx)) {
		// Only what the file stated: the transition dipoles below are response data and stand on
		// their own, so a file without an SCF dipole still gets those, anchored at the nuclear centre.
		if (vlx->scf.has_ground_state_dipole_moment) {
			const md_double3_t ground_state = vlx_scf_ground_state_dipole_moment(vlx);
			md_qm_publish_vec3_series(sys, MD_STR_LIT("dipole/ground_state/vector"), MD_STR_LIT("Ground State"), e_bohr, &ground_state, 1);
			md_qm_publish_origin(sys, MD_STR_LIT("dipole/ground_state/origin"), origin);
		}


		// One per excited state. The magnetic and velocity forms are different quantities in
		// different units, which is exactly why unit sits on the attribute and not on the group.
		if (num_states > 0) {
			const md_double3_t* electric = vlx_rsp_electric_transition_dipole_moments(vlx);
			const md_double3_t* magnetic = vlx_rsp_magnetic_transition_dipole_moments(vlx);
			const md_double3_t* velocity = vlx_rsp_velocity_transition_dipole_moments(vlx);

			if (electric) {
				md_qm_publish_vec3_series(sys, MD_STR_LIT("dipole/electric_transition/vector"), MD_STR_LIT("Electric Transition"), e_bohr, electric, num_states);
				md_qm_publish_origin(sys, MD_STR_LIT("dipole/electric_transition/origin"), origin);
			}
			if (magnetic) {
				md_qm_publish_vec3_series(sys, MD_STR_LIT("dipole/magnetic_transition/vector"), MD_STR_LIT("Magnetic Transition"), bohr_magneton, magnetic, num_states);
				md_qm_publish_origin(sys, MD_STR_LIT("dipole/magnetic_transition/origin"), origin);
			}
			if (velocity) {
				md_qm_publish_vec3_series(sys, MD_STR_LIT("dipole/velocity_transition/vector"), MD_STR_LIT("Velocity Transition"), bohr_velocity, velocity, num_states);
				md_qm_publish_origin(sys, MD_STR_LIT("dipole/velocity_transition/origin"), origin);
			}
		}
	}
}

// The core block, published the moment the system exists to hold it. Everything here is a straight
// pass-through from the file - a number or a piece of text that no later step looks at again - so
// the struct fields behind it exist only to carry the values across md_system_reset(), which clears
// the table and therefore has to happen between reading them and publishing them.
static bool vlx_publish_core(const vlx_t* vlx) {
	md_system_t* sys = vlx->sys;
	MD_ASSERT(sys);

	if (!sys->attributes.alloc) {
		MD_LOG_ERROR("Attribute table allocator not set; the system has not been initialised");
		return false;
	}

	// ---- Molecule level scalars. rank 0 is a single value, not an array of one. ----
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/molecular_charge"),          MD_STR_LIT("Molecular Charge"),			md_unit_none(),		vlx->molecular_charge);
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/nuclear_repulsion_energy"),  MD_STR_LIT("Nuclear Repulsion Energy"),	md_unit_hartree(),        vlx->nuclear_repulsion_energy);
	// The two facts about a calculation that are TEXT and nothing else - no consumer can derive them
	// from the columns, the way it can derive the SCF type from whether the spin channels share data.
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/spin_multiplicity"),         MD_STR_LIT("Spin Multiplicity"),		md_unit_none(), (double)vlx->spin_multiplicity);

	// The electron counts per spin channel. Not derivable from the occupations with the precision
	// this states them: a fractional occupation sums to something a consumer then has to round, and
	// which way to round is exactly the question this answers. They are also what tr(D S) is checked
	// against, which is the one cheap test that the density and the overlap agree.
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/electron_count/alpha"),      MD_STR_LIT("Alpha Electrons"),		md_unit_none(), (double)vlx->number_of_alpha_electrons);
	md_qm_publish_scalar(sys, MD_STR_LIT("vlx/electron_count/beta"),       MD_STR_LIT("Beta Electrons"),		md_unit_none(), (double)vlx->number_of_beta_electrons);

	md_qm_publish_str(sys, MD_STR_LIT("vlx/basis_set"),      MD_STR_LIT("Basis Set"),      vlx->basis_set_ident);
	md_qm_publish_str(sys, MD_STR_LIT("vlx/dft_functional"), MD_STR_LIT("DFT Functional"), vlx->dft_func_label);

	// The embedding potential the run was given, verbatim. Published because it is part of what the
	// calculation WAS and nothing else in the table records it; absent for a run without one, which
	// vlx_publish_str already handles by publishing nothing.
	md_qm_publish_str(sys, MD_STR_LIT("vlx/potfile"), MD_STR_LIT("Potential File"), vlx->potfile_text);



	// ---- The QM ATOM DOMAIN. ----
	//
	// The atoms this calculation covered, in ITS order and at ITS geometry. That is not the
	// system's atom set: a calculation can cover part of a loaded system - a chromophore inside a
	// protein - so the two spaces differ in length AND in order, and qm/atom/system_index is the
	// only bridge between them.
	//
	// Its own prefix, and NOT atom/*, which is the SYSTEM's atom domain: a consumer walking atom/
	// has no idea quantum chemistry exists and would index a QM column by system atom - silently,
	// and wrongly, on exactly the subset case this domain exists for. atom_property_query already
	// filters by extent and component count, but that filter passes a scalar QM column whenever the
	// two atom counts happen to agree, which is not a distinction worth resting on.
	//
	// Not under basis/ either, though the shell list indexes this space: the basis is one thing
	// defined OVER these atoms, and so are the normal modes below. A nuclear coordinate is not a
	// property of a basis set, and a file can carry a geometry without carrying a basis at all.
	// basis/shell/atom_index is an index INTO qm/atom, which is the relationship stated plainly.
	//
	// Angstrom for the coordinates, matching the system's own rather than the bohr the evaluator
	// works in: a consumer comparing this geometry against md_system_state_t should not have to
	// convert first. This is the geometry the CALCULATION was run at, which is not necessarily where
	// the system's atoms are now - a trajectory frame or an optimisation step moves them.
	md_qm_publish_atoms(sys, vlx->atomic_numbers, NULL, vlx->atom_coordinates, vlx->number_of_atoms);

	return true;
}

// Builds the system's atoms and state from the core block, and from here on every reader publishes
// straight into sys->attributes. It has to happen HERE, between the core block and everything else:
// md_system_reset() clears the attribute table, so a system built after the blocks were read would
// throw away everything they published.
//
// A NULL state means this file is SUPPLEMENTING a system somebody else loaded - its atoms and its
// state belong to that loader and are left exactly as they are, and only the table grows.
static bool vlx_system_begin(vlx_t* vlx, md_system_state_t* state) {
	MD_ASSERT(vlx);
	md_system_t* sys = vlx->sys;
	MD_ASSERT(sys);

	if (vlx->number_of_atoms == 0) {
		MD_LOG_ERROR("The veloxchem file contains no atoms");
		return false;
	}

	if (!sys->alloc) {
		MD_LOG_ERROR("System allocator not set");
		return false;
	}

	if (!state) {
		// Supplementing: no reset, no atoms, but the file's own core values still belong in the
		// table beside whatever the first loader put there.
		return vlx_publish_core(vlx);
	}

	if (!state->alloc) {
		MD_LOG_ERROR("State allocator not set");
		return false;
	}

	// The QM atoms, then the sites of the embedding potential when there is one (vlx_system_append_mm)
	const size_t num_atoms = vlx->number_of_atoms + vlx->mm.count;

	md_system_reset(sys);
	md_system_state_init(state, num_atoms);

	size_t capacity = MD_ROUND_UP(num_atoms, 16);

    md_array_resize(sys->atom.type_idx, capacity, sys->alloc);
	md_memset(sys->atom.type_idx,  0, md_array_bytes(sys->atom.type_idx));
    // The calculation's own atoms are its QM region (md_atom_data_t::qm); the sites of an embedding, appended after them,
    // are its environment
    md_array_resize(sys->atom.qm, num_atoms, sys->alloc);
    md_memset(sys->atom.qm, 0, num_atoms);

    md_particle_type_find_or_add(&sys->atom.type, MD_STR_LIT("Unk"), 0, 0.0f, 0.0f, 0, 0, sys->alloc);

	for (size_t i = 0; i < vlx->number_of_atoms; ++i) {
		state->xyz[i] = md_float3_set((float)vlx->atom_coordinates[i].x, (float)vlx->atom_coordinates[i].y, (float)vlx->atom_coordinates[i].z);
		
		md_atomic_number_t z = vlx->atomic_numbers[i];
		md_str_t sym  = md_atomic_number_symbol(z);
        float mass = md_atomic_number_mass(z);
		float radius = md_atomic_number_vdw_radius(z);
		uint32_t color = md_atomic_number_cpk_color(z);

		md_particle_type_idx_t type_idx = md_particle_type_find_or_add(&sys->atom.type, sym, z, mass, radius, color, 0, sys->alloc);
		sys->atom.type_idx[i] = type_idx;
		sys->atom.qm[i] = 1;
	}

	if (vlx->mm.count > 0) {
		vlx_system_append_mm(vlx, state, vlx->number_of_atoms);
	}

	sys->atom.count = num_atoms;
    state->num_atoms = sys->atom.count;

	// The fragments are residues, and what kind of residue (water, above all) is read from their atoms and bonds, by
	// md_system_infer as for a structure file.

	if (!vlx_publish_core(vlx)) {
		return false;
	}
	vlx_publish_mm(vlx);
	return true;
}


// Which system atom each QM atom is, or nothing at all when the two spaces coincide.
//
// The file cannot decide this for itself: the same h5 carries a local-to-global map whether it is
// opened standalone - where the QM atoms ARE the system's first atoms (an embedding's sites, when
// there are any, come after them) and the map must NOT be applied - or against a larger system,
// where it must. What resolves it is WHICH ENTRY POINT WAS CALLED, which is why
// this takes the answer as an argument rather than trying to work it out.
//
// Publishing nothing is not the same as leaving it alone: a stale map from a previous load would
// send every evaluation to the wrong atoms, so the standalone case actively removes it.
static void vlx_publish_atom_system_index(md_system_t* sys, const vlx_t* vlx, bool supplemental) {
	MD_ASSERT(sys);

	const md_str_t path = MD_STR_INIT("qm/atom/system_index");
	// Declared before the if: this is C, not the C++ side of the tree.
	const md_attribute_t* existing = md_attributes_find(&sys->attributes, path);
	if (existing) {
		md_attributes_remove(&sys->attributes, existing->id);
	}
	if (!supplemental) {
		return;
	}

	const size_t num_qm_atoms = vlx_number_of_atoms(vlx);
	const int* local_to_global = vlx_local_to_global_atom_idx(vlx);
	if (num_qm_atoms == 0 || !local_to_global) {
		return;
	}

	md_attribute_format_t format = {
		.type = MD_ATTRIBUTE_TYPE_U32, .components = 1, .rank = 1, .shape = { (uint32_t)num_qm_atoms },
	};
	md_attribute_id_t id = md_attributes_create(&sys->attributes, &(md_attribute_desc_t){
		.path   = path,
			.format = format,
			.unit   = md_unit_none(),
			.label  = MD_STR_INIT("System Atom Index"),
	});

	uint32_t* dst = (uint32_t*)md_attributes_data(&sys->attributes, id, MD_ATTRIBUTE_TYPE_U32);
	if (!dst) {
		if (id != MD_ATTRIBUTE_INVALID) md_attributes_remove(&sys->attributes, id);
		return;
	}
	for (size_t i = 0; i < num_qm_atoms; ++i) {
		dst[i] = (uint32_t)local_to_global[i];
	}
}

// A supplemental file's QM atoms are a region of the system it supplements (a QM/MM run against its
// MD system): they are flagged where the local-to-global map puts them - or, without a map, where the
// two atom spaces coincide, as the system's first atoms - and the rest of the system is their
// environment. The flags of an earlier supplement are cleared first, as its map is (see above).
static void vlx_flag_supplemental_qm_region(md_system_t* sys, const vlx_t* vlx) {
	MD_ASSERT(sys);
	const size_t num_atoms = sys->atom.count;
	const size_t num_qm_atoms = vlx_number_of_atoms(vlx);
	if (num_atoms == 0 || num_qm_atoms == 0) {
		return;
	}
	md_array_resize(sys->atom.qm, num_atoms, sys->alloc);
	md_memset(sys->atom.qm, 0, num_atoms);

	const int* local_to_global = vlx_local_to_global_atom_idx(vlx);
	for (size_t i = 0; i < num_qm_atoms; ++i) {
		const int idx = local_to_global ? local_to_global[i] : (int)i;
		if (idx >= 0 && (size_t)idx < num_atoms) {
			sys->atom.qm[idx] = 1;
		}
	}
}

bool md_vlx_system_init_from_file(md_system_t* sys, struct md_system_state_t* state, md_str_t filename, const md_load_desc_t* desc) {
    const md_executor_t* executor = desc ? desc->executor : NULL;
	MD_ASSERT(sys);

	// Heap backed, not temp backed - see vlx_create.
	vlx_t* vlx = vlx_create(md_get_heap_allocator(), sys);
	if (!vlx) {
		return false;
	}
	vlx->executor = executor;

	// The system is built from the core block and everything after it publishes into the table as it
	// is read - see vlx_system_begin. That is what makes the table a property of the LOAD: a system
	// carries its data the moment it is loaded, and a consumer finds it by asking the system. It
	// used to be published by the veloxchem UI component, which meant the data existed only because
	// that component was compiled in and had parsed the same file a second time.
	bool success = vlx_parse_file(vlx, filename, state);
	if (success) {
		vlx_publish_whole_file_attributes(sys, vlx);
		// Standalone: the QM atoms are the system's first atoms, so the map is cleared rather than written.
		vlx_publish_atom_system_index(sys, vlx, false);
	}

	vlx_destroy(vlx);
	return success;
}

bool md_vlx_system_supplement_from_file(md_system_t* sys, md_str_t filename, const md_load_desc_t* desc) {
    const md_executor_t* executor = desc ? desc->executor : NULL;
	MD_ASSERT(sys);

	if (!sys->attributes.alloc) {
		MD_LOG_ERROR("Cannot supplement a system which has not been initialised");
		return false;
	}

	// Heap backed, not temp backed - see vlx_create.
	vlx_t* vlx = vlx_create(md_get_heap_allocator(), sys);
	if (!vlx) {
		return false;
	}
	vlx->executor = executor;

	// A NULL state is what tells vlx_system_begin this file is supplementing: the atoms and the
	// state belong to whatever loaded the system first and are left alone, and this file only adds
	// to its table. Whether the file actually belongs to this system is
	// md_vlx_system_is_file_supplemental's question and the caller has already asked it.
	bool success = vlx_parse_file(vlx, filename, NULL);
	if (success) {
		vlx_publish_whole_file_attributes(sys, vlx);
		vlx_publish_atom_system_index(sys, vlx, true);
		vlx_flag_supplemental_qm_region(sys, vlx);
	}

	vlx_destroy(vlx);
	return success;
}

// Attempt to open the file and check if it can supplement the existing system with QM data
bool md_vlx_system_is_file_supplemental(const md_system_t* sys, md_str_t filename) {
	MD_ASSERT(sys);

	// Simple check here, we just check for the existence of a couple of fields in h5 file.

	md_str_t ext = md_path_ext(filename);
	if (!md_str_empty(ext)) {
        if (!md_str_eq_ignore_case(ext, MD_STR_LIT("h5")) && !md_str_eq_ignore_case(ext, MD_STR_LIT("hdf5"))) {
			// Unsupported file extension
			return false;
		}
	}

	// Ensure a zero terminated string for interfacing to HDF5
	char buf[2048];
	md_str_copy_to_char_buf(buf, sizeof(buf), filename);

	h5_error_scope_t h5_err_scope = h5_error_scope_begin();

	// Open an existing file
	hid_t file_id = H5Fopen(buf, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file_id == H5I_INVALID_HID) {
		MD_LOG_ERROR("Could not open HDF5 file: '"MD_STR_FMT"'", MD_STR_ARG(filename));
		h5_error_scope_end(h5_err_scope);
		return false;
	}

	bool result = false;
	
    if (h5_check_dataset_exists(file_id, "qm_atom_indices") &&
		h5_check_dataset_exists(file_id, "nuclear_charges"))
	{
		md_temp_scope_t temp_scope = md_temp_begin();
		md_allocator_i* temp_arena = md_temp_allocator(temp_scope);
		// Derive atomic numbers from nuclear charges and verify with qm_atom_indices that they are consistent with the loaded system.
        // This is a heuristic check, but it should be sufficient to determine if the file contains data that can supplement the existing system.
		
		size_t vlx_num_atoms = 0;
		if (!h5_read_scalar(&vlx_num_atoms, file_id, H5T_NATIVE_UINT64, "number_of_atoms")) {
			goto temp_done;
		}

		md_array(int) qm_atom_indices = md_array_create(int, vlx_num_atoms, temp_arena);
		md_array(int) nuclear_charges = md_array_create(int, vlx_num_atoms, temp_arena);
		
        if (h5_read_dataset_data(qm_atom_indices, vlx_num_atoms, file_id, H5T_NATIVE_INT32, "qm_atom_indices") &&
			h5_read_dataset_data(nuclear_charges, vlx_num_atoms, file_id, H5T_NATIVE_INT32, "nuclear_charges"))
		{
			bool match = true;
			for (size_t i = 0; i < vlx_num_atoms; ++i) {
                int idx = qm_atom_indices[i];
				int z = md_atom_atomic_number(&sys->atom, idx);
                if (z != nuclear_charges[i]) {
					match = false;
					break;
				}
			}
			result = match;
		}
	temp_done:
		md_temp_end(temp_scope);
	}

	H5Fclose(file_id);
	h5_error_scope_end(h5_err_scope);

	return result;
}

// Externally visible procedures

size_t vlx_number_of_atoms(const vlx_t* vlx) {
	if (vlx) return vlx->number_of_atoms;
	return 0;
}

size_t vlx_number_of_electrons(const vlx_t* vlx, vlx_spin_t spin) {
	if (vlx) {
		if (spin == VLX_SPIN_ALPHA) {
			return vlx->number_of_alpha_electrons;
		} else if (spin == VLX_SPIN_BETA) {
			return vlx->number_of_beta_electrons;
		}
	}
	return 0;
}

const md_double3_t* vlx_atom_coordinates(const vlx_t* vlx) {
	if (vlx) return vlx->atom_coordinates;
	return NULL;
}

const uint8_t* vlx_atomic_numbers(const vlx_t* vlx) {
	if (vlx) return vlx->atomic_numbers;
	return NULL;
}

const int* vlx_local_to_global_atom_idx(const vlx_t* vlx) {
	if (vlx) return vlx->local_to_global_atom_idx;
	return NULL;
}

md_double3_t vlx_scf_ground_state_dipole_moment(const vlx_t* vlx) {
	if (vlx) return vlx->scf.ground_state_dipole_moment;
	return (md_double3_t){0};
}



size_t vlx_scf_number_of_molecular_orbitals(const vlx_t* vlx) {
	if (vlx) {
		return number_of_molecular_orbitals(&vlx->scf.alpha);
	}
	return 0;
}

const double* vlx_scf_mo_occupancy(const vlx_t* vlx, vlx_spin_t type) {
	if (vlx) {
		if (type == VLX_SPIN_ALPHA) {
			return vlx->scf.alpha.occupancy.data;
		} 
		else if (type == VLX_SPIN_BETA) {
			return vlx->scf.beta.occupancy.data;
		}
	}
	return NULL;
}

const double* vlx_scf_mo_energy(const vlx_t* vlx, vlx_spin_t type) {
	if (vlx) {
		if (type == VLX_SPIN_ALPHA) {
			return vlx->scf.alpha.energy.data;
		}
		else if (type == VLX_SPIN_BETA) {
			return vlx->scf.beta.energy.data;
		}
	}
	return NULL;
}

bool vlx_gto_basis_extract(md_gto_basis_t* out, const vlx_t* vlx, md_allocator_i* alloc) {
	if (!vlx || !out) return false;
	MD_ASSERT(alloc);

	md_memset(out, 0, sizeof(*out));

	int natoms   = (int)vlx->number_of_atoms;
	int max_angl = compute_max_angular_momentum(&vlx->basis_set, vlx->atomic_numbers, vlx->number_of_atoms);

	// Emit one shell per contracted function, ordered angl -> atom -> func.
	// MO coefficient vectors stored in vlx are already permuted to this order
	// by build_ao_remap() applied at parse time.
	for (int angl = 0; angl <= max_angl; angl++) {
		for (int atomidx = 0; atomidx < natoms; atomidx++) {
			int idelem = vlx->atomic_numbers[atomidx];
			basis_func_t basis_funcs[128];
			size_t num_basis_funcs = basis_set_extract_atomic_basis_func_angl(
				basis_funcs, MD_COUNTOF(basis_funcs), &vlx->basis_set, idelem, angl);

			for (size_t funcidx = 0; funcidx < num_basis_funcs; funcidx++) {
				const basis_func_t* bf = &basis_funcs[funcidx];
				md_gto_shell_t shell = {
					.atom_idx         = (uint32_t)atomidx,
					.primitive_offset = out->num_primitives,
					.num_primitives   = (uint32_t)bf->count,
					.l                = (uint32_t)angl,
				};
				md_array_push(out->shells, shell, alloc);
				out->num_shells++;

				for (int ip = 0; ip < bf->count; ip++) {
					md_array_push(out->alpha, (float)bf->exponents[ip], alloc);
					md_array_push(out->coeff, (float)bf->normalization_coefficients[ip], alloc);
					out->num_primitives++;
				}
			}
		}
	}
	return out->num_shells > 0;
}


