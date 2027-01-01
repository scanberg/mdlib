#pragma once

#include <stdbool.h>
#include <core/md_str.h>

struct md_system_t;
struct md_load_desc_t;
struct md_system_state_t;
struct md_executor_t;

// VeloxChem (.h5 / .out) reader.
//
// THE ENTIRE SURFACE IS THE THREE ENTRY POINTS BELOW. There is no vlx object, no accessor for one,
// and no type describing what the file held: a file is parsed into an md_system_t and everything it
// carried is read back out of that system - its atoms, its state, and its ATTRIBUTE TABLE. The
// reader's own representation is an implementation detail of md_vlx.c which does not outlive the
// call, so nothing downstream can depend on it and no consumer has to keep a parser alive to ask a
// question. See the ATTRIBUTES section of md_system.h for how the table is read.
//
// What a parsed file publishes, and where:
//
//   ATOMS AND STATE      the system's own atom list and coordinates (md_system_t / md_system_state_t)
//
//   EMBEDDING            a polarizable embedding run names the potential it ran with in its SCF
//                        settings (scf/potfile): the .pot as it was given to VeloxChem, which is not
//                        in the .h5 and is looked for beside it (see vlx_resolve_potfile). Its sites are
//                        APPENDED to the system's atoms, after the QM atoms: QM atom i is still system
//                        atom i. Each fragment becomes a component named for its residue (VeloxChem's
//                        _pe/_npe tag dropped) and numbered by its fragment number, the components in
//                        the order of those numbers, and the QM atoms one component "QM". A site
//                        without an element is a virtual site. A potential that is not found, that
//                        VeloxChem would have refused, or whose polarizable sites do not count the
//                        run's induced dipoles is not the one the run used: the environment is left out
//                        with a log line - the load itself does not fail. A PyFraME JSON potential is
//                        not read. A supplemental load never adds it: that system's atoms are not
//                        this reader's
//
//   atom/charge                                              {N} over the SYSTEM's atoms, when the
//   atom/polarizability                                      embedding was added: each site's charge
//                                                            (e) and isotropic polarizability (bohr^3,
//                                                            a third of the trace); zero
//                                                            polarizability is a non polarizable site.
//                                                            NAN for the QM atoms, which are no sites
//   atom/induced_dipole                                      {N} x 3, e bohr, over the SYSTEM's atoms,
//                                                            when the embedding was added and the run
//                                                            kept its induced dipoles: each site's
//                                                            converged induced dipole, zero for a non
//                                                            polarizable site, NAN for the QM atoms
//   vlx/scf/embedding/induced_dipole                         {P} x 3, e bohr: the same as the file
//                                                            holds them, over the POLARIZABLE sites
//                                                            only, in the .pot's row order (fika's)
//                                                            - published whether or not the
//                                                            environment could be added
//
//   vlx/scf/gostshyp/tessera/{coordinate,normal}             {T} x 3: the GOSTSHYP cavity of a run under pressure,
//                                                            one point (tessera) per row, Å and unit normals. On the
//                                                            scaled van der Waals sphere of one QM atom each. Those
//                                                            whose amplitude came out negative VeloxChem drops
//   vlx/scf/gostshyp/tessera/area                            {T} Å^2, as the switching left it (smaller where the
//                                                            spheres overlap, down to nothing)
//   vlx/scf/gostshyp/tessera/{amplitude,exponent}            {T}: the normalized 3D Gaussian on each tessera,
//                                                            (zeta/pi)^(3/2) exp(-zeta r^2) with its amplitude p
//                                                            (Eh bohr^3) - zeta is what the file calls its 'width',
//                                                            Å^-2 here, and zeta a is constant
//   vlx/scf/gostshyp/tessera/decay_length                    {T} Å, <rho|g> / (-d/dn <rho|g>). The amplitudes hold the
//                                                            pressure: p (-d/dn <rho|g>) = P a
//   vlx/scf/gostshyp/tessera/atom_index                      {T} u32, the QM atom whose sphere it lies on
//   vlx/scf/gostshyp/tessera/{lebedev_weight,switching}      {T}: what the area is made of,
//                                                            a = w R^2 F - the Lebedev weight w (the point's solid
//                                                            angle, 4 pi over a sphere) and the switching F
//   vlx/scf/gostshyp/sphere_radius                           {A} Å, of each QM atom's sphere: from its tesserae; an
//                                                            atom without any (buried) takes its element's, or the
//                                                            radius scale times its van der Waals radius
//   vlx/scf/gostshyp/pressure                                rank 0, GPa
//   vlx/scf/gostshyp/{num_lebedev_points,radius_scale}       rank 0: how the cavity was made - the Lebedev
//   vlx/scf/gostshyp/discretization                          points per sphere, the scale of the van der Waals
//                                                            radii (the file's 'tssf') and the discretization
//                                                            ('swig': switching Gaussians), {1} string
//   vlx/scf/gostshyp/{r_ext,switching_threshold}             rank 0: the switching of 'swig' is evaluated on
//                                                            the spheres grown by r_ext (Å), and a point is
//                                                            kept where it is above the threshold
//   vlx/molecular_charge, vlx/nuclear_repulsion_energy,      rank 0, single values
//   vlx/spin_multiplicity, vlx/electron_count/{alpha,beta}
//   vlx/basis_set, vlx/dft_functional, vlx/potfile           rank 1 {1} strings
//   vlx/scf/type, vlx/rsp/type, vlx/opt/type                 rank 1 {1} strings: WHICH kind of run
//                                                            this was, lowercased enumerator names.
//                                                            Absent when the file does not say,
//                                                            which is what a consumer treats as
//                                                            unknown. Text rather than an integer
//                                                            so nothing stored depends on an
//                                                            internal enum ordering.
//   vlx/scf/history/*                                        {I} per SCF iteration
//   vlx/scf/orbital/{alpha,beta}/*                           {M} per molecular orbital, aliased to
//                                                            orbital/{alpha,beta}/* as well
//   vlx/rsp/{oscillator,rotatory}_strength                   {S} per excited state
//   vlx/rsp/frequency, vlx/rsp/{cpp,tpa}/*                   {F} over the response frequencies
//   vlx/rsp/rixs/*                                           {P}, {C}, and {F,P} for the 2D maps,
//                                                            plus scattering_amplitude_{re,im}
//                                                            {F,P,3,3} - the complex tensor as
//                                                            two real attributes, because a
//                                                            value has one type
//   vlx/rsp/nto/lambda                                       {S,Lmax}, Lmax = min(occupied, virtual,
//                                                            32); a row is zero past its state's last
//                                                            pair. Computed on demand, a state at a
//                                                            time: slice by state
//   vlx/rsp/nto/{particle,hole}/coefficient                  {S,Lmax,A}, computed on demand with the
//                                                            weights - one decomposition per state
//                                                            gives all three - and kept (every
//                                                            state's when they fit in 256 MB). Read
//                                                            a state once on a worker thread to
//                                                            have it ready without waiting
//   vlx/rsp/transition_density/<name>/{factor,weight}        {S,R,A} and {S,R}: an excited state's
//                                                            attachment, detachment and difference
//                                                            densities as their factors (read with
//                                                            md_qm_density_factors), computed on
//                                                            demand: slice by state
//   vlx/rsp/solution_matrix, vlx/rsp/num_{core,valence,       the raw response eigenvectors and the
//   virtual}                                                  occupied/virtual split they are
//                                                             indexed by. Not meant for direct
//                                                             consumption - they are what the NTOs
//                                                             and transition densities above are
//                                                             computed from with no reader in reach.
//                                                             Virtual: read from the file a state at
//                                                             a time, so the file has to stay where
//                                                             it was
//   vlx/xps/*                                                {C} per core-hole state, one path per
//                                                            field of the record
//   vlx/vib/*                                                {D} per normal mode, plus
//                                                            vlx/vib/raman_activity {E,D} - one row
//                                                            per external frequency
//   vlx/opt/{energy,coordinate}                              {P} per optimisation step;
//                                                            vlx/opt/state_index and
//                                                            vlx/opt/irc_ts_index are rank 0
//   atom/<dataset name>                                      per atom properties from the file; NAN
//                                                            for the embedding's sites when they are
//                                                            atoms of the system
//   orbital/{alpha,beta}/coefficient                         {M,A} MO coefficients, Cartesian AO
//                                                            order - see the AO CONVENTION block in
//                                                            md_gto.h. Virtual: the orbitals asked
//                                                            for are read from the file (a run of
//                                                            them at once: md_attribute_slice_rows),
//                                                            so the file has to stay where it was
//   orbital/{total,difference}/density/tiles                 {W} u32, the SCF density as tiles that were made before
//                                                            and kept in the file, or beside it in
//                                                            '<file>.mdlib', and are of this calculation
//                                                            (md_vlx.c says how they are kept; this reader
//                                                            never writes any). Read with
//                                                            md_qm_density_dmat_read. Virtual: the file
//                                                            has to stay where it was
//   basis/shell/*, basis/primitive/*                         the GTO basis, in the format neutral
//                                                            layout md_gto_basis_extract_attributes
//                                                            reads
//   basis/overlap                                            {A,A} the AO overlap, in the same
//                                                            Cartesian order and convention as the
//                                                            coefficients, and singular with it
//   qm/atom/{atomic_number,coordinate}                       the QM ATOM DOMAIN - the atoms this
//                                                            calculation covered, in its order and
//                                                            at its geometry. NOT the system's
//                                                            atoms; basis/shell/atom_index indexes
//                                                            THIS space, and qm/atom/system_index
//                                                            is the only bridge across
//   qm/atom/normal_mode                                      {M,N} x 3, one displacement per QM
//                                                            atom per mode
//   dipole/{ground_state,electric_transition,                each a vector and an origin of the same
//           magnetic_transition,velocity_transition}/*       shape, anchored at the centre of charge
//
// Most are read with md_attribute_extract_f32; the multi axis ones by building an
// md_attribute_slice_t, asking md_attribute_slice_count how big it is and extracting into that.
//
// A block the file does not contain publishes nothing, so a consumer asks the attribute table what
// is there rather than asking a reader what it parsed.
//
// The vlx/ prefix is deliberate for the format specific tree: these are one program's output, and a
// path is a promise, so a quantity moves to a format neutral name once a second loader produces the
// same thing rather than in anticipation of one. atom/, orbital/, basis/, qm/ and dipole/ are
// already format neutral conventions which md_system.h documents, so those land there directly.
//
// Publishing is idempotent: a path already present is replaced, so loading another file into the
// same system leaves no stale series behind.

#ifdef __cplusplus
extern "C" {
#endif

// Parse a VeloxChem .h5 or .out file into a system, replacing its atoms, its state and its
// attribute table with what the file carried. The executor of desc (may be NULL) is what the loader's
// heavy loops run on: the conversion of the orbitals to Cartesian AOs.
bool md_vlx_system_init_from_file(struct md_system_t* sys, struct md_system_state_t* state, md_str_t filename, const struct md_load_desc_t* desc);

// For a file whose atoms are a subset of an ALREADY loaded system - see
// md_vlx_system_is_file_supplemental, which is how a caller decides between the two. Parses and
// publishes onto that system, leaving its atoms and its state untouched where
// md_vlx_system_init_from_file would replace them.
bool md_vlx_system_supplement_from_file(struct md_system_t* sys, md_str_t filename, const struct md_load_desc_t* desc);

bool md_vlx_system_is_file_supplemental(const struct md_system_t* sys, md_str_t filename);

#ifdef __cplusplus
}
#endif
