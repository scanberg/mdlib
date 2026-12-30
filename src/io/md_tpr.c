#include <md_tpr.h>
#include <md_io.h>
#include <md_xdr.h>

#include <md_system.h>
#include <md_nonbonded.h>
#include <md_element.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_file.h>
#include <core/md_str.h>
#include <core/md_unit.h>
#include <core/md_vec_math.h>

#include <stdlib.h>
#include <math.h>

// The layout follows GROMACS' own reader (src/gromacs/fileio/tpxio.cpp), which is the only
// specification the format has. The names of the version constants below are GROMACS' tpxv_*
// names, so a condition here can be checked against the corresponding one there.
//
// A file is an XDR encoded header followed by a body:
//
//   header   'VERSION ...' string, precision (4 or 8), tpx version and generation, atom count,
//            flags saying which of box / topology / coordinates / velocities / forces /
//            simulation parameters follow, and, since tpx 119, the byte size of the body.
//   body     box, topology, x, v, f, then the simulation parameters. Of those only the first part is
//            read: the periodic boundary type and the fields up to and including the non-bonded
//            interactions (cut-offs, modifiers, dielectric constants, Ewald tolerances).
//
// The simulation parameters are not meant to be read by anything but GROMACS itself: every tpx version
// may add or remove fields, and unlike the topology no generation number promises anything about them.
// So they are read only for versions whose layout is known here (up to TPX_VERSION_IR_MAX), following
// the conditions of GROMACS' do_inputrec field by field.
//
// Before tpx 119 the body is XDR encoded like the header. From 119 on it is written by GROMACS'
// in-memory serializer instead: still big endian, but every value takes its native size (a bool or
// uchar is 1 byte, a ushort 2) with no padding, and a string is a u64 length followed by its bytes.
// Everything else - ints, int64, floats, doubles - is identical in the two encodings.

// tpx versions, GROMACS' tpxv_* names
enum {
    tpxv_Pre96Version51 = 51,
    tpxv_Pre96Version53 = 53,
    tpxv_Pre96Version56 = 56,
    tpxv_Pre96Version57 = 57,                   // Oldest version GROMACS can not read
    tpxv_Pre96Version59 = 59,
    tpxv_Pre96Version60 = 60,
    tpxv_Pre96Version61 = 61,
    tpxv_Pre96Version62 = 62,
    tpxv_Pre96Version63 = 63,
    tpxv_Pre96Version65 = 65,
    tpxv_Pre96Version66 = 66,
    tpxv_Pre96Version67 = 67,
    tpxv_Pre96Version68 = 68,
    tpxv_Pre96Version69 = 69,
    tpxv_Pre96Version70 = 70,
    tpxv_Pre96Version72 = 72,
    tpxv_Pre96Version76 = 76,
    tpxv_Pre96Version77 = 77,
    tpxv_Pre96Version78 = 78,
    tpxv_Pre96Version79 = 79,
    tpxv_Pre96Version81 = 81,
    tpxv_Pre96Version82 = 82,
    tpxv_Pre96Version90 = 90,
    tpxv_Pre96Version93 = 93,
    tpxv_Pre96Version94 = 94,
    tpxv_RestrictedBendingAndCombinedAngleTorsionPotentials = 98,
    tpxv_RemoveObsoleteParameters1 = 100,
    tpxv_IntermolecularBondeds = 103,
    tpxv_RemoveTwinRange = 108,
    tpxv_RemoveImplicitSolvation = 113,
    tpxv_GenericInternalParameters = 117,
    tpxv_VSite2FD = 118,
    tpxv_AddSizeField = 119,
    tpxv_StoreNonBondedInteractionExclusionGroup = 120,
    tpxv_VSite1 = 121,
    tpxv_MTS = 122,
    tpxv_RemoveTholeRfac = 127,
    tpxv_RemoveAtomtypes = 128,
    tpxv_EnsembleTemperature = 129,
    tpxv_MassRepartitioning = 131,
    tpxv_VerletBufferPressureTol = 133,
    tpxv_HandleMartiniBondedBStateParametersProperly = 134,
    tpxv_NNPotIFuncType = 137,
    tpxv_AwhHistogramTolerance = 138,           // GROMACS 2026
    tpxv_OutputControlInKeyValueTree = 139,
    tpxv_CmapBState = 140,
};

// The newest version whose simulation parameters can be read: the leading part of do_inputrec is known
// up to here. Checked against GROMACS 2026.1 and the development branch after it.
#define TPX_VERSION_IR_MAX tpxv_CmapBState

// tpx topology generations. The topology of a file is readable when its generation is known, even
// if the file version itself is newer than anything listed above.
enum {
    TPX_GENERATION_ADD_SIZE_FIELD = 27,
    TPX_GENERATION_MAX            = 29,
};

// GROMACS interaction function types (InteractionFunction in ifunc.h), in GROMACS' order. The
// order is the file format: the interaction lists of a molecule type are stored one per type, in
// exactly this order, and only types that existed when the file was written are present (see
// ftupd below).
enum {
    F_BONDS, F_G96BONDS, F_MORSE, F_CUBICBONDS, F_CONNBONDS, F_HARMONIC, F_FENEBONDS, F_TABBONDS,
    F_TABBONDSNC, F_RESTRBONDS, F_ANGLES, F_G96ANGLES, F_RESTRANGLES, F_LINEAR_ANGLES,
    F_CROSS_BOND_BONDS, F_CROSS_BOND_ANGLES, F_UREY_BRADLEY, F_QUARTIC_ANGLES, F_TABANGLES, F_PDIHS,
    F_RBDIHS, F_RESTRDIHS, F_CBTDIHS, F_FOURDIHS, F_IDIHS, F_PIDIHS, F_TABDIHS, F_CMAP, F_GB12, F_GB13,
    F_GB14, F_GBPOL, F_NPSOLVATION, F_LJ14, F_COUL14, F_LJC14_Q, F_LJC_PAIRS_NB, F_LJ, F_BHAM, F_LJ_LR,
    F_BHAM_LR, F_DISPCORR, F_COUL_SR, F_COUL_LR, F_RF_EXCL, F_COUL_RECIP, F_LJ_RECIP, F_DPD,
    F_POLARIZATION, F_WATER_POL, F_THOLE_POL, F_ANHARM_POL, F_POSRES, F_FBPOSRES, F_DISRES,
    F_DISRESVIOL, F_ORIRES, F_ORIRESDEV, F_ANGRES, F_ANGRESZ, F_DIHRES, F_DIHRESVIOL, F_CONSTR,
    F_CONSTRNC, F_SETTLE, F_VSITE1, F_VSITE2, F_VSITE2FD, F_VSITE3, F_VSITE3FD, F_VSITE3FAD,
    F_VSITE3OUT, F_VSITE4FD, F_VSITE4FDN, F_VSITEN, F_COM_PULL, F_DENSITYFITTING, F_EQM, F_ENNPOT,
    F_EPOT, F_EKIN, F_ETOT, F_ECONSERVED, F_TEMP, F_VTEMP, F_PDISPCORR, F_PRES, F_DVDL_CONSTR, F_DVDL,
    F_DKDL, F_DVDL_COUL, F_DVDL_VDW, F_DVDL_BONDED, F_DVDL_RESTRAINT, F_DVDL_TEMPERATURE,
    F_NRE
};
MD_STATIC_ASSERT(F_NRE == 95, "The interaction function list must match GROMACS'");

// Function types added after the oldest supported version: a file older than 'version' does not
// have the type, so its interaction list is absent and every type number from 'ftype' up is one
// lower in the file than it is here. Ascending by type, then by version, as GROMACS' ftupd.
typedef struct ftupd_t {
    int version;
    int ftype;
} ftupd_t;

static const ftupd_t ftupd[] = {
    { tpxv_Pre96Version70, F_RESTRBONDS },
    { tpxv_RestrictedBendingAndCombinedAngleTorsionPotentials, F_RESTRANGLES },
    { tpxv_Pre96Version76, F_LINEAR_ANGLES },
    { tpxv_RestrictedBendingAndCombinedAngleTorsionPotentials, F_RESTRDIHS },
    { tpxv_RestrictedBendingAndCombinedAngleTorsionPotentials, F_CBTDIHS },
    { tpxv_Pre96Version65, F_CMAP },
    { tpxv_Pre96Version60, F_GB12 },
    { tpxv_Pre96Version61, F_GB13 },
    { tpxv_Pre96Version61, F_GB14 },
    { tpxv_Pre96Version72, F_GBPOL },
    { tpxv_Pre96Version72, F_NPSOLVATION },
    { tpxv_Pre96Version93, F_LJ_RECIP },
    { tpxv_Pre96Version76, F_ANHARM_POL },
    { tpxv_Pre96Version90, F_FBPOSRES },
    { tpxv_VSite1, F_VSITE1 },
    { tpxv_VSite2FD, F_VSITE2FD },
    { tpxv_GenericInternalParameters, F_DENSITYFITTING },
    { tpxv_NNPotIFuncType, F_ENNPOT },
    { tpxv_Pre96Version69, F_VTEMP },
    { tpxv_Pre96Version66, F_PDISPCORR },
    { tpxv_Pre96Version79, F_DVDL_COUL },
    { tpxv_Pre96Version79, F_DVDL_VDW },
    { tpxv_Pre96Version79, F_DVDL_BONDED },
    { tpxv_Pre96Version79, F_DVDL_RESTRAINT },
    { tpxv_Pre96Version79, F_DVDL_TEMPERATURE },
};

// Number of SimulationAtomGroupType entries (temperature coupling, energy output, ... QM/MM)
#define TPR_NUM_ATOM_GROUP_TYPES 10

// Sanity bound for any string in the file (names, the version string)
#define TPR_MAX_STRING_LENGTH (1 << 16)

// ### READER ###
// A cursor that knows which of the two encodings it is reading.

typedef struct tpr_reader_t {
    md_xdr_t xdr;
    bool     in_memory;     // Body written by the in-memory serializer (tpx >= 119)
    bool     dbl;           // Reals are doubles
    int      version;
} tpr_reader_t;

static inline bool rd_ok(const tpr_reader_t* r) {
    return md_xdr_ok(&r->xdr);
}

static inline void rd_fail(tpr_reader_t* r) {
    r->xdr.error = true;
}

static inline int32_t rd_int(tpr_reader_t* r) {
    int32_t v;
    md_xdr_read_i32(&r->xdr, &v);
    return v;
}

// An int that is a count or a size: negative means the file is corrupt
static inline size_t rd_count(tpr_reader_t* r) {
    const int32_t v = rd_int(r);
    if (v < 0) {
        rd_fail(r);
        return 0;
    }
    return (size_t)v;
}

static inline int64_t rd_int64(tpr_reader_t* r) {
    int64_t v;
    md_xdr_read_i64(&r->xdr, &v);
    return v;
}

static inline bool rd_bool(tpr_reader_t* r) {
    if (r->in_memory) {
        const uint8_t* p = md_xdr_take(&r->xdr, 1);
        return p && *p;
    }
    return rd_int(r) != 0;
}

static inline uint8_t rd_uchar(tpr_reader_t* r) {
    if (r->in_memory) {
        const uint8_t* p = md_xdr_take(&r->xdr, 1);
        return p ? *p : 0;
    }
    return (uint8_t)rd_int(r);
}

static inline uint16_t rd_ushort(tpr_reader_t* r) {
    if (r->in_memory) {
        const uint8_t* p = md_xdr_take(&r->xdr, 2);
        return p ? (uint16_t)((p[0] << 8) | p[1]) : 0;
    }
    return (uint16_t)rd_int(r);
}

static inline double rd_real(tpr_reader_t* r) {
    if (r->dbl) {
        double v;
        md_xdr_read_f64(&r->xdr, &v);
        return v;
    }
    float v;
    md_xdr_read_f32(&r->xdr, &v);
    return v;
}

static inline void skip_bytes(tpr_reader_t* r, size_t count, size_t size) {
    if (count > SIZE_MAX / size) {
        rd_fail(r);
        return;
    }
    md_xdr_skip(&r->xdr, count * size);
}

static inline void skip_ints (tpr_reader_t* r, size_t count) { skip_bytes(r, count, 4); }
static inline void skip_reals(tpr_reader_t* r, size_t count) { skip_bytes(r, count, r->dbl ? 8 : 4); }

// Reads count reals into dst as floats
static void rd_reals(tpr_reader_t* r, float* dst, size_t count) {
    const size_t size = r->dbl ? 8 : 4;
    const uint8_t* p = (count <= SIZE_MAX / size) ? md_xdr_take(&r->xdr, count * size) : NULL;
    if (!p) {
        rd_fail(r);
        md_memset(dst, 0, count * sizeof(float));
        return;
    }
    if (r->dbl) {
        for (size_t i = 0; i < count; ++i) dst[i] = (float)md_xdr_load_f64(p + i * 8);
    } else {
        md_xdr_load_f32_array(dst, p, count);
    }
}

// The string is a view into the buffer
static md_str_t rd_string(tpr_reader_t* r) {
    md_str_t str = {0};
    if (r->in_memory) {
        uint64_t len;
        md_xdr_read_u64(&r->xdr, &len);
        const uint8_t* p = (len <= TPR_MAX_STRING_LENGTH) ? md_xdr_take(&r->xdr, (size_t)len) : NULL;
        if (!p) {
            rd_fail(r);
            return str;
        }
        str = (md_str_t){ (const char*)p, (size_t)len };
    } else {
        // GROMACS writes the length including the terminating zero, followed by an XDR string
        // (length without it, then the characters padded to a multiple of 4)
        rd_int(r);
        md_xdr_read_string(&r->xdr, &str, TPR_MAX_STRING_LENGTH);
    }
    // Writers have been known to include the terminating zero in the characters
    while (str.len > 0 && str.ptr[str.len - 1] == '\0') {
        str.len -= 1;
    }
    return str;
}

// ### TOPOLOGY ###

typedef struct tpr_symtab_t {
    size_t count;
    md_str_t* str;
    int32_t* type_idx;      // [count] The non-bonded type of the atoms which have the string as their type's name, -1: no atom yet
} tpr_symtab_t;

// The index of a string, -1 when it is not one
static int32_t rd_symidx(tpr_reader_t* r, const tpr_symtab_t* symtab) {
    const int32_t idx = rd_int(r);
    if (!rd_ok(r) || idx < 0 || (size_t)idx >= symtab->count) {
        rd_fail(r);
        return -1;
    }
    return idx;
}

static md_str_t rd_symstr(tpr_reader_t* r, const tpr_symtab_t* symtab) {
    const int32_t idx = rd_symidx(r, symtab);
    return idx < 0 ? (md_str_t){0} : symtab->str[idx];
}

static inline bool ftype_absent(int ftype, int version) {
    for (size_t k = 0; k < MD_COUNTOF(ftupd); ++k) {
        if (version < ftupd[k].version && ftype == ftupd[k].ftype) {
            return true;
        }
    }
    return false;
}

// The parameters of one interaction type are not needed, only their size: ints and reals
static bool skip_iparams(tpr_reader_t* r, int ftype) {
    const int v = r->version;
    size_t ni = 0;
    size_t nr = 0;

    switch (ftype) {
    case F_ANGLES:
    case F_G96ANGLES:
    case F_BONDS:
    case F_G96BONDS:
    case F_HARMONIC:
    case F_IDIHS:
    case F_LINEAR_ANGLES:
        nr = 4;
        break;
    case F_RESTRANGLES:
    case F_RESTRDIHS:
        nr = (v < tpxv_HandleMartiniBondedBStateParametersProperly) ? 2 : 4;
        break;
    case F_FENEBONDS:
        nr = 2;
        break;
    case F_RESTRBONDS:
        nr = 8;
        break;
    case F_TABBONDS:
    case F_TABBONDSNC:
    case F_TABANGLES:
    case F_TABDIHS:
        nr = 2; ni = 1;
        break;
    case F_CROSS_BOND_BONDS:
        nr = 3;
        break;
    case F_CROSS_BOND_ANGLES:
        nr = 4;
        break;
    case F_UREY_BRADLEY:
        nr = (v >= tpxv_Pre96Version79) ? 8 : 4;
        break;
    case F_QUARTIC_ANGLES:
        nr = 6;
        break;
    case F_BHAM:
        nr = 3;
        break;
    case F_MORSE:
        nr = (v >= tpxv_Pre96Version79) ? 6 : 3;
        break;
    case F_CUBICBONDS:
        nr = 3;
        break;
    case F_CONNBONDS:
        break;
    case F_POLARIZATION:
        nr = 1;
        break;
    case F_ANHARM_POL:
        nr = 3;
        break;
    case F_WATER_POL:
        nr = 6;
        break;
    case F_THOLE_POL:
        nr = (v < tpxv_RemoveTholeRfac) ? 4 : 3;
        break;
    case F_LJ:
        nr = 2;
        break;
    case F_LJ14:
        nr = 4;
        break;
    case F_LJC14_Q:
        nr = 5;
        break;
    case F_LJC_PAIRS_NB:
        nr = 4;
        break;
    case F_PDIHS:
    case F_PIDIHS:
    case F_ANGRES:
    case F_ANGRESZ:
        nr = 4; ni = 1;
        break;
    case F_DISRES:
        ni = 2; nr = 4;
        break;
    case F_ORIRES:
        ni = 3; nr = 3;
        break;
    case F_DIHRES:
        if (v < tpxv_Pre96Version82) {
            ni = 2; nr = 3;
        } else {
            nr = 6;
        }
        break;
    case F_POSRES:
        nr = 12;
        break;
    case F_FBPOSRES:
        ni = 1; nr = 5;
        break;
    case F_CBTDIHS:
        nr = (v < tpxv_HandleMartiniBondedBStateParametersProperly) ? 6 : 12;
        break;
    case F_RBDIHS:
    case F_FOURDIHS:
        nr = 12;
        break;
    case F_CONSTR:
    case F_CONSTRNC:
    case F_SETTLE:
        nr = 2;
        break;
    case F_VSITE1:
        break;
    case F_VSITE2:
    case F_VSITE2FD:
        nr = 1;
        break;
    case F_VSITE3:
    case F_VSITE3FD:
    case F_VSITE3FAD:
        nr = 2;
        break;
    case F_VSITE3OUT:
    case F_VSITE4FD:
    case F_VSITE4FDN:
        nr = 3;
        break;
    case F_VSITEN:
        ni = 1; nr = 1;
        break;
    case F_GB12:
    case F_GB13:
    case F_GB14:
        if (v < tpxv_Pre96Version68)          nr += 4;
        if (v < tpxv_RemoveImplicitSolvation) nr += 5;
        break;
    case F_CMAP:
        ni = 2;
        break;
    default:
        MD_LOG_ERROR("TPR: Unknown interaction function type %d", ftype);
        rd_fail(r);
        return false;
    }

    skip_ints(r, ni);
    skip_reals(r, nr);
    return true;
}

// Number of atoms of the virtual site types, the first being the site itself
static int vsite_num_atoms(int ftype) {
    switch (ftype) {
    case F_VSITE1:    return 2;
    case F_VSITE2:
    case F_VSITE2FD:  return 3;
    case F_VSITE3:
    case F_VSITE3FD:
    case F_VSITE3FAD:
    case F_VSITE3OUT: return 4;
    case F_VSITE4FD:
    case F_VSITE4FDN: return 5;
    case F_VSITEN:    return 2;
    default:          return 0;
    }
}

// The two particle types GROMACS flags as chemical bonds (IF_CHEMBOND). SETTLE is the third kind.
static bool is_chemical_bond(int ftype) {
    switch (ftype) {
    case F_BONDS:
    case F_G96BONDS:
    case F_MORSE:
    case F_CUBICBONDS:
    case F_CONNBONDS:
    case F_FENEBONDS:
    case F_TABBONDS:
    case F_POLARIZATION:
    case F_ANHARM_POL:
    case F_CONSTR:
        return true;
    default:
        return false;
    }
}

// The types which hold two atoms at a distance without GROMACS counting them as a chemical bond (no IF_CHEMBOND, no
// exclusions): harmonic potentials (bond type 6), tabulated bonds without exclusions (9), restraint potentials (10) and
// constraints without a connection (constraint type 2). An elastic network is written as harmonic potentials as often
// as not (martinize2, martinize-nucleotide); the rest are restraints.
static bool is_elastic_bond(int ftype) {
    switch (ftype) {
    case F_HARMONIC:
    case F_TABBONDSNC:
    case F_RESTRBONDS:
    case F_CONSTRNC:
        return true;
    default:
        return false;
    }
}

static inline void push_pair(md_array(md_atom_pair_t)* pairs, int32_t a, int32_t b, size_t num_atoms, tpr_reader_t* r, md_allocator_i* alloc) {
    if (a < 0 || b < 0 || (size_t)a >= num_atoms || (size_t)b >= num_atoms) {
        rd_fail(r);
        return;
    }
    if (a == b) return;
    md_atom_pair_t pair = {{ MD_MIN(a, b), MD_MAX(a, b) }};
    md_array_push(*pairs, pair, alloc);
}

// Reads the interaction lists of a molecule type (or the intermolecular ones) and keeps the pairs
// that make up the connectivity, and those held by elastic bonds (is_elastic_bond) apart. Atom indices are validated
// against num_atoms.
static void rd_ilists(tpr_reader_t* r, md_array(md_atom_pair_t)* pairs, md_array(md_atom_pair_t)* elastic, size_t num_atoms, md_allocator_i* alloc) {
    for (int ftype = 0; ftype < F_NRE && rd_ok(r); ++ftype) {
        if (ftype_absent(ftype, r->version)) {
            continue;
        }

        const size_t n = rd_count(r);
        const uint8_t* p = (n <= SIZE_MAX / 4) ? md_xdr_take(&r->xdr, n * 4) : NULL;
        if (!p) {
            rd_fail(r);
            return;
        }
#define IATOM(i) md_xdr_load_i32(p + (size_t)(i) * 4)

        if (ftype == F_SETTLE) {
            // A SETTLE is one water: the oxygen and its two hydrogens. Files older than tpx 78
            // store only the oxygen, the hydrogens being the two atoms after it.
            const bool old = r->version < tpxv_Pre96Version78;
            const size_t stride = old ? 2 : 4;
            for (size_t i = 0; i + stride <= n; i += stride) {
                const int32_t o  = IATOM(i + 1);
                const int32_t h1 = old ? o + 1 : IATOM(i + 2);
                const int32_t h2 = old ? o + 2 : IATOM(i + 3);
                push_pair(pairs, o, h1, num_atoms, r, alloc);
                push_pair(pairs, o, h2, num_atoms, r, alloc);
            }
        } else if (is_chemical_bond(ftype)) {
            for (size_t i = 0; i + 3 <= n; i += 3) {
                push_pair(pairs, IATOM(i + 1), IATOM(i + 2), num_atoms, r, alloc);
            }
        } else if (is_elastic_bond(ftype)) {
            for (size_t i = 0; i + 3 <= n; i += 3) {
                push_pair(elastic, IATOM(i + 1), IATOM(i + 2), num_atoms, r, alloc);
            }
        } else if (vsite_num_atoms(ftype)) {
            // The site to its first constructing atom. An N-site is stored as one entry per
            // constructing atom, and only the first of those is wanted.
            const size_t stride = 1 + (size_t)vsite_num_atoms(ftype);
            int32_t prev_site = -1;
            for (size_t i = 0; i + stride <= n; i += stride) {
                const int32_t site = IATOM(i + 1);
                if (ftype == F_VSITEN && site == prev_site) continue;
                push_pair(pairs, site, IATOM(i + 2), num_atoms, r, alloc);
                prev_site = site;
            }
        }
#undef IATOM
    }
}

static int compare_pair(const void* a, const void* b) {
    const md_atom_pair_t* pa = (const md_atom_pair_t*)a;
    const md_atom_pair_t* pb = (const md_atom_pair_t*)b;
    if (pa->idx[0] != pb->idx[0]) return pa->idx[0] < pb->idx[0] ? -1 : 1;
    if (pa->idx[1] != pb->idx[1]) return pa->idx[1] < pb->idx[1] ? -1 : 1;
    return 0;
}

// Removes from the sorted pairs those which are also in the sorted other: an elastic bond doubling a chemical one
static size_t remove_sorted_pairs(md_atom_pair_t* pairs, size_t count, const md_atom_pair_t* other, size_t other_count) {
    size_t out = 0, j = 0;
    for (size_t i = 0; i < count; ++i) {
        while (j < other_count && compare_pair(&other[j], &pairs[i]) < 0) ++j;
        if (j < other_count && compare_pair(&other[j], &pairs[i]) == 0) continue;
        pairs[out++] = pairs[i];
    }
    return out;
}

// Sorts and removes duplicates (a bond and a constraint between the same pair, say)
static size_t sort_unique_pairs(md_atom_pair_t* pairs, size_t count) {
    if (count < 2) return count;
    qsort(pairs, count, sizeof(md_atom_pair_t), compare_pair);
    size_t out = 1;
    for (size_t i = 1; i < count; ++i) {
        if (compare_pair(&pairs[i], &pairs[out - 1]) != 0) {
            pairs[out++] = pairs[i];
        }
    }
    return out;
}

// ## Systems cut out of a larger one
// 'gmx convert-tpr -n' (once tpbconv) writes the atoms of an index group as one molecule type, named as the system. The
// atoms, their names, charges, bonds and coordinates are right. The rest is not (src/gromacs/tools/convert_tpr.cpp):
//   - Exclusions, until GROMACS 2021: a removed atom keeps its list when an atom it excluded is left. There are then more
//     lists than atoms, and nothing says which list is whose.
//   - Residues: the number of an atom's residue is compared with the new number of the residue before it. After a removed
//     residue the two differ within a residue also, and each atom starts a residue, until the new numbers have caught up.
//   - Force field types: the names are left as they were, so atom i has the type name of atom i of the larger system. The
//     indices of the types are right.
//   - Groups: also left as they were, one number for each atom of the larger system.
static bool is_cut_system(const md_tpr_data_t* data) {
    return data->num_moltypes == 1 && md_str_eq(data->moltypes[0].name, data->name);
}

// Joins the residues which cutting split (is_cut_system): in a row, with the same name, number and insertion code, and no
// atom name twice. grompp starts a residue where one of the three changes, so it never writes two alike in a row. The
// atom names tell apart those which became neighbors by what was removed between them.
static void join_split_residues(md_tpr_moltype_t* mt) {
    // Only residues in the order of their atoms, all with atoms
    int32_t last = -1;
    for (size_t i = 0; i < mt->num_atoms; ++i) {
        const int32_t k = mt->atoms[i].residue;
        if (k != last && k != last + 1) return;
        last = k;
    }
    if ((size_t)(last + 1) != mt->num_residues) return;

    size_t count = 0;       // Residues so far
    size_t beg = 0;         // First atom of the last of them
    int32_t prev = -1;      // Residue in the file of the atom before
    for (size_t i = 0; i < mt->num_atoms; ++i) {
        const int32_t k = mt->atoms[i].residue;
        if (k != prev) {
            const md_tpr_residue_t res = mt->residues[k];
            const md_tpr_residue_t* cur = count ? &mt->residues[count - 1] : NULL;
            bool join = cur && cur->nr == res.nr && cur->ic == res.ic && md_str_eq(cur->name, res.name);
            for (size_t a = i; join && a < mt->num_atoms && mt->atoms[a].residue == k; ++a) {
                for (size_t b = beg; join && b < i; ++b) {
                    join = !md_str_eq(mt->atoms[a].name, mt->atoms[b].name);
                }
            }
            if (!join) {
                mt->residues[count++] = res;
                beg = i;
            }
            prev = k;
        }
        mt->atoms[i].residue = (int32_t)count - 1;
    }
    if (count < mt->num_residues) {
        MD_LOG_INFO("TPR: The system was cut out of a larger one (gmx convert-tpr), which split residues: %zu were joined to %zu", mt->num_residues, count);
        md_array_shrink(mt->residues, count);
        mt->num_residues = count;
    }
}

static void rd_moltype(tpr_reader_t* r, md_tpr_moltype_t* mt, const md_tpr_data_t* data, const tpr_symtab_t* symtab, md_allocator_i* alloc) {
    mt->name = rd_symstr(r, symtab);
    const bool cut = is_cut_system(data);

    const size_t num_atoms = rd_count(r);
    const size_t num_res   = rd_count(r);
    // Every atom takes at least 36 bytes in the file, so anything claiming more than fits is corrupt
    if (!rd_ok(r) || num_atoms > md_xdr_remaining(&r->xdr) / 36 || num_res > num_atoms) {
        rd_fail(r);
        return;
    }

    mt->atoms = md_array_create(md_tpr_atom_t, num_atoms, alloc);
    mt->residues = md_array_create(md_tpr_residue_t, num_res, alloc);
    mt->num_atoms = num_atoms;
    mt->num_residues = num_res;
    if ((num_atoms && !mt->atoms) || (num_res && !mt->residues)) {
        rd_fail(r);
        return;
    }

    for (size_t i = 0; i < num_atoms; ++i) {
        md_tpr_atom_t* atom = &mt->atoms[i];
        atom->mass   = (float)rd_real(r);
        atom->charge = (float)rd_real(r);
        skip_reals(r, 2);                           // B state mass and charge
        atom->type_idx = rd_ushort(r);
        rd_ushort(r);                               // B state type
        atom->ptype = (uint8_t)rd_int(r);
        atom->residue = rd_int(r);
        atom->atomic_number = rd_int(r);
        if (atom->residue < 0 || (size_t)atom->residue >= num_res) {
            rd_fail(r);
        }
    }
    for (size_t i = 0; i < num_atoms; ++i) mt->atoms[i].name = rd_symstr(r, symtab);
    bool types_agree = true;                        // A type's name is the name of one type
    for (size_t i = 0; i < num_atoms; ++i) {
        const int32_t sym = rd_symidx(r, symtab);
        if (sym < 0) return;
        mt->atoms[i].type = symtab->str[sym];
        if (symtab->type_idx[sym] == -1) symtab->type_idx[sym] = mt->atoms[i].type_idx;
        types_agree &= symtab->type_idx[sym] == mt->atoms[i].type_idx;
    }
    if (cut && !types_agree) {
        MD_LOG_INFO("TPR: The system was cut out of a larger one (gmx convert-tpr), which left the names of the force field types to the wrong atoms: they are not read");
        for (size_t i = 0; i < num_atoms; ++i) mt->atoms[i].type = (md_str_t){0};
    }
    for (size_t i = 0; i < num_atoms; ++i) rd_symstr(r, symtab);    // B state type name

    for (size_t i = 0; i < num_res; ++i) {
        md_tpr_residue_t* res = &mt->residues[i];
        res->name = rd_symstr(r, symtab);
        if (r->version >= tpxv_Pre96Version63) {
            res->nr = rd_int(r);
            const uint8_t ic = rd_uchar(r);
            res->ic = (ic >= 32 && ic < 127) ? (char)ic : ' ';
        } else {
            res->nr = (int32_t)i + 1;
            res->ic = ' ';
        }
    }
    if (cut && rd_ok(r)) {
        join_split_residues(mt);
    }

    md_array(md_atom_pair_t) bonds = 0;
    md_array(md_atom_pair_t) elastic = 0;
    rd_ilists(r, &bonds, &elastic, num_atoms, alloc);
    mt->num_bonds = sort_unique_pairs(bonds, md_array_size(bonds));
    if (bonds) md_array_shrink(bonds, mt->num_bonds);
    mt->bonds = bonds;
    mt->num_elastic_bonds = remove_sorted_pairs(elastic, sort_unique_pairs(elastic, md_array_size(elastic)), mt->bonds, mt->num_bonds);
    if (elastic) md_array_shrink(elastic, mt->num_elastic_bonds);
    mt->elastic_bonds = elastic;

    // Charge groups (obsolete but still written)
    const size_t num_cg = rd_count(r);
    skip_ints(r, num_cg + 1);

    // Exclusions: a list of lists, one list per atom, each including the atom itself
    const size_t num_lists = rd_count(r);
    const size_t num_elem  = rd_count(r);
    const bool lists_lost = cut && num_lists > 0 && num_lists != num_atoms;
    if (!rd_ok(r) || (num_lists > num_atoms && !lists_lost) || num_elem > md_xdr_remaining(&r->xdr) / 4) {
        if (rd_ok(r)) MD_LOG_ERROR("TPR: Molecule type '" MD_STR_FMT "' has %zu exclusion lists with %zu entries for %zu atoms", MD_STR_ARG(mt->name), num_lists, num_elem, num_atoms);
        rd_fail(r);
        return;
    }
    const uint8_t* ranges = md_xdr_take(&r->xdr, (num_lists + 1) * 4);
    const uint8_t* elems  = md_xdr_take(&r->xdr, num_elem * 4);
    if (!ranges || (num_elem && !elems)) {
        rd_fail(r);
        return;
    }
    if (lists_lost) {
        MD_LOG_INFO("TPR: The system was cut out of a larger one (gmx convert-tpr), which left %zu exclusion lists for %zu atoms: the exclusions are not known", num_lists, num_atoms);
        mt->excl_unknown = true;
        return;
    }
    if (num_elem > 0 && num_atoms) {
        uint32_t* off  = md_alloc(alloc, sizeof(uint32_t) * (num_atoms + 1));
        uint32_t* excl = md_alloc(alloc, sizeof(uint32_t) * num_elem);
        uint32_t n = 0;
        off[0] = 0;
        for (size_t i = 0; i < num_atoms; ++i) {
            if (i < num_lists) {
                const int32_t beg = md_xdr_load_i32(ranges + i * 4);
                const int32_t end = md_xdr_load_i32(ranges + (i + 1) * 4);
                if (beg < 0 || end < beg || (size_t)end > num_elem) {
                    rd_fail(r);
                    break;
                }
                const uint32_t row = n;
                for (int32_t k = beg; k < end; ++k) {
                    const int32_t j = md_xdr_load_i32(elems + (size_t)k * 4);
                    if (j < 0 || (size_t)j >= num_atoms) {
                        rd_fail(r);
                        break;
                    }
                    if ((size_t)j == i) continue;
                    // Insertion into the sorted row, which is short
                    uint32_t y = n++;
                    while (y > row && excl[y - 1] > (uint32_t)j) {
                        excl[y] = excl[y - 1];
                        --y;
                    }
                    excl[y] = (uint32_t)j;
                }
            }
            off[i + 1] = n;
        }
        if (rd_ok(r) && n > 0) {
            mt->excl_offset = off;
            mt->excl = excl;
        } else {
            md_free(alloc, off, sizeof(uint32_t) * (num_atoms + 1));
            md_free(alloc, excl, sizeof(uint32_t) * num_elem);
        }
    }
}

static void rd_mtop(tpr_reader_t* r, md_tpr_data_t* data, md_str_t version_string, md_allocator_i* alloc, md_allocator_i* temp_alloc) {
    // ## Symbol table: every name in the topology, referred to by index from here on
    tpr_symtab_t symtab = {0};
    {
        const size_t count = rd_count(r);
        if (!rd_ok(r) || count > md_xdr_remaining(&r->xdr) / 4) {
            rd_fail(r);
            return;
        }
        md_str_t* views = md_alloc(temp_alloc, (count + 1) * sizeof(md_str_t));
        size_t total = version_string.len;
        for (size_t i = 0; i < count && rd_ok(r); ++i) {
            views[i] = rd_string(r);
            total += views[i].len;
        }
        if (!rd_ok(r)) return;

        // The strings are views into the file buffer: copy them into one block the data owns
        data->str_data = md_alloc(alloc, total + 1);
        data->str_size = total + 1;
        char* dst = data->str_data;
        md_memcpy(dst, version_string.ptr, version_string.len);
        data->version_string = (md_str_t){ dst, version_string.len };
        dst += version_string.len;
        for (size_t i = 0; i < count; ++i) {
            md_memcpy(dst, views[i].ptr, views[i].len);
            views[i].ptr = dst;
            dst += views[i].len;
        }
        *dst = '\0';
        symtab.count = count;
        symtab.str = views;
        symtab.type_idx = md_alloc(temp_alloc, (count + 1) * sizeof(int32_t));
        for (size_t i = 0; i < count; ++i) symtab.type_idx[i] = -1;
    }

    data->name = rd_symstr(r, &symtab);

    // ## Force field parameters
    // Skipped, except for the Lennard-Jones parameters of the non-bonded types. grompp writes the
    // non-bonded interactions first, as the full num_nb_types x num_nb_types table of type pairs.
    {
        const size_t num_nb_types = rd_count(r);
        const size_t num_types = rd_count(r);
        if (!rd_ok(r) || num_types > md_xdr_remaining(&r->xdr) / 4) {
            rd_fail(r);
            return;
        }
        int32_t* functype = md_alloc(temp_alloc, (num_types + 1) * sizeof(int32_t));
        for (size_t i = 0; i < num_types; ++i) {
            functype[i] = rd_int(r);
        }
        data->repulsion_power = 12.0;
        if (r->version >= tpxv_Pre96Version66) {
            md_xdr_read_f64(&r->xdr, &data->repulsion_power);   // Always a double
        }
        data->fudge_qq = (float)rd_real(r);
        if (!rd_ok(r) || num_nb_types > num_types) {
            rd_fail(r);
            return;
        }
        const size_t num_pairs = num_nb_types * num_nb_types;
        if (num_pairs > num_types) {
            rd_fail(r);
            return;
        }
        data->lj = md_array_create(md_tpr_lj_t, num_pairs, alloc);
        data->num_nb_types = num_nb_types;
        if (num_pairs) md_memset(data->lj, 0, num_pairs * sizeof(md_tpr_lj_t));
        bool all_lj = num_pairs > 0;

        for (size_t i = 0; i < num_types && rd_ok(r); ++i) {
            // The type numbers in the file are those of the version that wrote it
            int ftype = functype[i];
            for (size_t k = 0; k < MD_COUNTOF(ftupd); ++k) {
                if (r->version < ftupd[k].version && ftype >= ftupd[k].ftype) {
                    ftype += 1;
                }
            }
            if (i < num_pairs) {
                if (ftype == F_LJ) {
                    md_tpr_lj_t* lj = &data->lj[i];
                    lj->c6  = (float)rd_real(r);
                    lj->c12 = (float)rd_real(r);
                    continue;
                }
                all_lj = false;
            }
            skip_iparams(r, ftype);
        }
        data->nb_is_lj = all_lj;
        if (!all_lj && num_pairs) {
            // A table of mixed or other forms is not Lennard-Jones: leave nothing half filled in
            md_memset(data->lj, 0, num_pairs * sizeof(md_tpr_lj_t));
        }
    }

    // ## Molecule types
    {
        const size_t count = rd_count(r);
        if (!rd_ok(r) || count > md_xdr_remaining(&r->xdr) / 8) {
            rd_fail(r);
            return;
        }
        data->moltypes = md_array_create(md_tpr_moltype_t, count, alloc);
        if (count) md_memset(data->moltypes, 0, count * sizeof(md_tpr_moltype_t));
        data->num_moltypes = count;
        for (size_t i = 0; i < count && rd_ok(r); ++i) {
            rd_moltype(r, &data->moltypes[i], data, &symtab, alloc);
        }
    }

    // ## Molecule blocks
    size_t num_atoms = 0;
    {
        const size_t count = rd_count(r);
        if (!rd_ok(r) || count > md_xdr_remaining(&r->xdr) / 20) {
            rd_fail(r);
            return;
        }
        data->molblocks = md_array_create(md_tpr_molblock_t, count, alloc);
        data->num_molblocks = count;
        for (size_t i = 0; i < count && rd_ok(r); ++i) {
            md_tpr_molblock_t* mb = &data->molblocks[i];
            mb->moltype = rd_int(r);
            mb->nmol = rd_int(r);
            const int32_t atoms_per_mol = rd_int(r);
            if (mb->moltype < 0 || (size_t)mb->moltype >= data->num_moltypes || mb->nmol < 0 ||
                atoms_per_mol < 0 || (size_t)atoms_per_mol != data->moltypes[mb->moltype].num_atoms) {
                MD_LOG_ERROR("TPR: Molecule block %zu is inconsistent with its molecule type", i);
                rd_fail(r);
                return;
            }
            num_atoms += (size_t)mb->nmol * (size_t)atoms_per_mol;
            // Position restraint reference coordinates, A and B state
            skip_reals(r, rd_count(r) * 3);
            skip_reals(r, rd_count(r) * 3);
        }
    }

    const int32_t natoms = rd_int(r);
    if (!rd_ok(r) || natoms < 0 || (size_t)natoms != num_atoms) {
        MD_LOG_ERROR("TPR: The molecule blocks describe %zu atoms, the topology %d", num_atoms, natoms);
        rd_fail(r);
        return;
    }
    data->num_atoms = num_atoms;

    // ## Intermolecular interactions, in global atom indices
    if (r->version >= tpxv_IntermolecularBondeds) {
        if (rd_bool(r)) {
            md_array(md_atom_pair_t) bonds = 0;
            md_array(md_atom_pair_t) elastic = 0;
            rd_ilists(r, &bonds, &elastic, num_atoms, alloc);
            data->num_intermolecular_bonds = sort_unique_pairs(bonds, md_array_size(bonds));
            data->intermolecular_bonds = bonds;
            data->num_intermolecular_elastic_bonds = remove_sorted_pairs(elastic, sort_unique_pairs(elastic, md_array_size(elastic)), bonds, data->num_intermolecular_bonds);
            data->intermolecular_elastic_bonds = elastic;
        }
    }

    // ## Everything after this is skipped, but has to be read through to get to the coordinates

    // Particle types (removed in tpx 128)
    if (r->version < tpxv_RemoveAtomtypes) {
        const size_t count = rd_count(r);
        if (r->version < tpxv_RemoveImplicitSolvation) {
            skip_reals(r, 3 * count);
        }
        skip_ints(r, count);                        // Atomic numbers
        if (r->version >= tpxv_Pre96Version60 && r->version < tpxv_RemoveImplicitSolvation) {
            skip_reals(r, 2 * count);
        }
    }

    // CMAP grids, each extent x extent points of 4 reals
    if (r->version >= tpxv_Pre96Version65) {
        const size_t num_grids = rd_count(r);
        const size_t extent = rd_count(r);
        if (extent > 0 && num_grids > SIZE_MAX / 4 / extent / extent) {
            rd_fail(r);
            return;
        }
        skip_reals(r, num_grids * extent * extent * 4);
    }

    // ## Atom groups (GROMACS' do_groups): the groups of each type as indices into the group names, the group names as
    // indices into the symbol table, and the group of each atom of each type (none: every atom is in the type's first)
    MD_STATIC_ASSERT(TPR_NUM_ATOM_GROUP_TYPES == MD_TPR_GROUP_TYPE_COUNT, "The group types of the file");
    for (int i = 0; i < TPR_NUM_ATOM_GROUP_TYPES && rd_ok(r); ++i) {
        const size_t count = rd_count(r);
        if (!rd_ok(r) || count > 256 || count > md_xdr_remaining(&r->xdr) / 4) {
            rd_fail(r);
            return;
        }
        md_tpr_groups_t* g = &data->groups[i];
        g->count = count;
        g->name_idx = count ? md_array_create(int32_t, count, alloc) : NULL;
        for (size_t k = 0; k < count; ++k) g->name_idx[k] = rd_int(r);
    }
    {
        const size_t count = rd_count(r);
        if (!rd_ok(r) || count > md_xdr_remaining(&r->xdr) / 4) {
            rd_fail(r);
            return;
        }
        data->num_group_names = count;
        data->group_names = count ? md_array_create(md_str_t, count, alloc) : NULL;
        for (size_t k = 0; k < count && rd_ok(r); ++k) data->group_names[k] = rd_symstr(r, &symtab);
    }
    for (int i = 0; i < TPR_NUM_ATOM_GROUP_TYPES && rd_ok(r); ++i) {
        md_tpr_groups_t* g = &data->groups[i];
        for (size_t k = 0; k < g->count; ++k) {
            if (g->name_idx[k] < 0 || (size_t)g->name_idx[k] >= data->num_group_names) {
                MD_LOG_ERROR("TPR: A group of type %d names group %d of %zu", i, g->name_idx[k], data->num_group_names);
                rd_fail(r);
                return;
            }
        }
        const size_t count = rd_count(r);
        if (rd_ok(r) && count > num_atoms && is_cut_system(data)) {
            // The groups of the atoms of the larger system
            if (g->count > 1) {
                MD_LOG_INFO("TPR: The system was cut out of a larger one (gmx convert-tpr), which left the groups of type %d as those of %zu atoms: they are not read", i, count);
            }
            skip_bytes(r, count, r->in_memory ? 1 : 4);
            g->count = 0;
            continue;
        }
        if (!rd_ok(r) || (count && count != num_atoms)) {
            MD_LOG_ERROR("TPR: The groups of type %d are given for %zu atoms of %zu", i, count, num_atoms);
            rd_fail(r);
            return;
        }
        if (!count) continue;
        if (count > md_xdr_remaining(&r->xdr) / (r->in_memory ? 1 : 4)) {
            rd_fail(r);
            return;
        }
        g->atom_group = md_array_create(uint8_t, count, alloc);
        for (size_t a = 0; a < count; ++a) {
            // The number after the last group is that of the atoms in none: comm-grps leaves out the atoms the option
            // does not name, and those frozen in every dimension
            const uint8_t v = rd_uchar(r);
            if (v > g->count) {
                MD_LOG_ERROR("TPR: Atom %zu is in group %u of type %d, which has %zu", a, v, i, g->count);
                rd_fail(r);
                return;
            }
            g->atom_group[a] = v;
        }
    }

    if (r->version >= tpxv_StoreNonBondedInteractionExclusionGroup) {
        const int64_t count = rd_int64(r);
        if (count < 0) {
            rd_fail(r);
            return;
        }
        skip_ints(r, (size_t)count);
    }
}

// ### SIMULATION PARAMETERS ###

// The leading part of GROMACS' do_inputrec, up to the non-bonded interactions and the Ewald parameters,
// which is all that is kept. Field by field in GROMACS' order, under GROMACS' version conditions.
static void rd_ir_nonbonded(tpr_reader_t* r, md_tpr_nonbonded_t* nb) {
    const int v = r->version;

    rd_int(r);                                      // Integrator
    if (v >= tpxv_Pre96Version62) {
        rd_int64(r);                                // nsteps
        rd_int64(r);                                // init_step
    } else {
        rd_int(r);
        rd_int(r);
    }
    rd_int(r);                                      // simulation_part

    if (v >= tpxv_MTS) {
        // Multiple time stepping: the levels are only counted when it is used, and none are then written
        // otherwise (a reading t_inputrec starts without levels)
        const bool use_mts = rd_bool(r);
        const size_t num_levels = use_mts ? rd_count(r) : 0;
        if (num_levels > 16) {
            rd_fail(r);
            return;
        }
        skip_ints(r, 2 * num_levels);               // Force groups and step factor per level
    }
    if (v >= tpxv_MassRepartitioning) {
        rd_real(r);                                 // Mass repartition factor
    }
    if (v >= tpxv_EnsembleTemperature) {
        rd_int(r);                                  // Ensemble temperature setting
        rd_real(r);                                 // Ensemble temperature
    }
    if (v >= tpxv_Pre96Version67 && v < tpxv_OutputControlInKeyValueTree) {
        rd_int(r);                                  // nstcalcenergy
    }

    int32_t scheme = MD_TPR_CUTOFF_SCHEME_GROUP;
    if (v >= tpxv_Pre96Version81) {
        scheme = rd_int(r);
        if (v < tpxv_Pre96Version94) {
            // The order of the two was inverted
            scheme = (scheme == 0) ? MD_TPR_CUTOFF_SCHEME_GROUP : MD_TPR_CUTOFF_SCHEME_VERLET;
        }
    }
    rd_int(r);                                      // Once ns_type
    rd_int(r);                                      // nstlist
    rd_int(r);                                      // Once ndelta
    rd_real(r);                                     // rtpi
    rd_int(r);                                      // nstcomm
    rd_int(r);                                      // comm_mode
    if (v < tpxv_RemoveObsoleteParameters1) {
        rd_int(r);                                  // nstcheckpoint
    }
    rd_int(r);                                      // nstcgsteep
    rd_int(r);                                      // nbfgscorr
    if (v < tpxv_OutputControlInKeyValueTree) {
        skip_ints(r, 6);                            // nstlog, nstxout, nstvout, nstfout, nstenergy, nstxout_compressed
    }
    if (v >= tpxv_Pre96Version59) {
        md_xdr_skip(&r->xdr, 16);                   // init_t and delta_t, doubles
    } else {
        skip_reals(r, 2);
    }
    if (v < tpxv_OutputControlInKeyValueTree) {
        rd_real(r);                                 // x_compression_precision
    }
    if (v >= tpxv_Pre96Version81) {
        rd_real(r);                                 // verletbuf_tol
    }
    if (v >= tpxv_VerletBufferPressureTol) {
        rd_real(r);                                 // Verlet buffer pressure tolerance
    }
    const float rlist = (float)rd_real(r);
    if (v >= tpxv_Pre96Version67 && v < tpxv_RemoveTwinRange) {
        rd_real(r);                                 // rlistlong
    }
    if (v >= tpxv_Pre96Version82 && v != tpxv_Pre96Version90) {
        rd_int(r);                                  // nstcalclr
    }

    const int32_t coulomb_type = rd_int(r);
    int32_t coulomb_modifier;
    if (v >= tpxv_Pre96Version81) {
        coulomb_modifier = rd_int(r);
    } else {
        coulomb_modifier = (scheme == MD_TPR_CUTOFF_SCHEME_VERLET) ? MD_TPR_MODIFIER_POT_SHIFT : MD_TPR_MODIFIER_NONE;
    }
    const float rcoulomb_switch = (float)rd_real(r);
    const float rcoulomb = (float)rd_real(r);

    const int32_t vdw_type = rd_int(r);
    int32_t vdw_modifier;
    if (v >= tpxv_Pre96Version81) {
        vdw_modifier = rd_int(r);
    } else {
        vdw_modifier = (scheme == MD_TPR_CUTOFF_SCHEME_VERLET) ? MD_TPR_MODIFIER_POT_SHIFT : MD_TPR_MODIFIER_NONE;
    }
    const float rvdw_switch = (float)rd_real(r);
    const float rvdw = (float)rd_real(r);
    const int32_t disp_corr = rd_int(r);
    const float epsilon_r = (float)rd_real(r);
    const float epsilon_rf = (float)rd_real(r);
    rd_real(r);                                     // Table extension

    if (v < tpxv_RemoveImplicitSolvation) {
        rd_int(r);
        rd_int(r);
        rd_real(r);
        rd_real(r);
        rd_int(r);
        skip_reals(r, 4);
        if (v >= tpxv_Pre96Version60) {
            rd_real(r);
            rd_int(r);
        }
        rd_real(r);
    }
    if (v >= tpxv_Pre96Version81) {
        rd_real(r);                                 // Fourier spacing
    }
    skip_ints(r, 4);                                // nkx, nky, nkz, pme_order
    const float ewald_rtol = (float)rd_real(r);
    float ewald_rtol_lj = ewald_rtol;
    if (v >= tpxv_Pre96Version93) {
        ewald_rtol_lj = (float)rd_real(r);
    }
    rd_int(r);                                      // Ewald geometry
    rd_real(r);                                     // Surface dielectric constant
    if (v < tpxv_RemoveObsoleteParameters1) {
        rd_bool(r);                                 // bOptFFT
    }
    int32_t ljpme_comb_rule = 0;
    if (v >= tpxv_Pre96Version93) {
        ljpme_comb_rule = rd_int(r);
    }

    // Whatever went wrong, what is read is only kept when all of it makes sense
    const bool sane = rd_ok(r) &&
        coulomb_type >= 0 && coulomb_type <= MD_TPR_COULOMB_FMM &&
        vdw_type >= 0 && vdw_type <= MD_TPR_VDW_PME &&
        coulomb_modifier >= 0 && coulomb_modifier <= MD_TPR_MODIFIER_FORCE_SWITCH &&
        vdw_modifier >= 0 && vdw_modifier <= MD_TPR_MODIFIER_FORCE_SWITCH &&
        disp_corr >= 0 && disp_corr <= MD_TPR_DISP_CORR_ALL_ENER &&
        (scheme == MD_TPR_CUTOFF_SCHEME_VERLET || scheme == MD_TPR_CUTOFF_SCHEME_GROUP) &&
        rvdw >= 0.0f && rvdw < 1000.0f && rcoulomb >= 0.0f && rcoulomb < 1000.0f &&
        rvdw_switch >= 0.0f && rvdw_switch <= rvdw + 1.0e-6f && rcoulomb_switch >= 0.0f &&
        epsilon_r >= 0.0f && epsilon_rf >= 0.0f && (ljpme_comb_rule == 0 || ljpme_comb_rule == 1);
    if (!sane) {
        MD_LOG_INFO("TPR: The non-bonded settings of the simulation parameters could not be read (tpx version %d)", v);
        return;
    }

    *nb = (md_tpr_nonbonded_t){
        .valid = true,
        .cutoff_scheme = scheme,
        .rlist = rlist,
        .vdw_type = vdw_type,
        .vdw_modifier = vdw_modifier,
        .rvdw_switch = rvdw_switch,
        .rvdw = rvdw,
        .coulomb_type = coulomb_type,
        .coulomb_modifier = coulomb_modifier,
        .rcoulomb_switch = rcoulomb_switch,
        .rcoulomb = rcoulomb,
        .epsilon_r = epsilon_r,
        .epsilon_rf = epsilon_rf,
        .disp_corr = disp_corr,
        .ewald_rtol = ewald_rtol,
        .ewald_rtol_lj = ewald_rtol_lj,
        .ljpme_comb_rule = ljpme_comb_rule,
    };
}

// ### FILE ###

bool md_tpr_data_parse_buffer(md_tpr_data_t* data, const void* buffer, size_t size, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);
    md_memset(data, 0, sizeof(md_tpr_data_t));
    data->pbc = MD_TPR_PBC_UNSET;

    if (!buffer || size == 0) {
        MD_LOG_ERROR("TPR: Empty input");
        return false;
    }

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);
    bool result = false;

    // ## Header (always XDR)
    tpr_reader_t hdr = { .xdr = md_xdr_init(buffer, size) };

    const md_str_t version_string = rd_string(&hdr);
    if (!rd_ok(&hdr) || !md_str_begins_with(version_string, MD_STR_LIT("VERSION"))) {
        MD_LOG_ERROR("TPR: Not a GROMACS run input file");
        goto done;
    }

    const int32_t precision = rd_int(&hdr);
    if (precision != 4 && precision != 8) {
        MD_LOG_ERROR("TPR: Unknown precision, reals are %d bytes", precision);
        goto done;
    }
    hdr.dbl = precision == 8;

    const int32_t version = rd_int(&hdr);
    hdr.version = version;
    if (version >= tpxv_Pre96Version77 && version <= tpxv_Pre96Version79) {
        rd_string(&hdr);                            // File tag, misplaced in these versions
    }
    const int32_t generation = rd_int(&hdr);
    if (version >= tpxv_Pre96Version81) {
        rd_string(&hdr);                            // File tag
    }
    if (!rd_ok(&hdr)) {
        MD_LOG_ERROR("TPR: Truncated header");
        goto done;
    }
    if (version <= tpxv_Pre96Version57) {
        MD_LOG_ERROR("TPR: File version %d is older than GROMACS 4.0 and not supported", version);
        goto done;
    }
    if (generation > TPX_GENERATION_MAX) {
        MD_LOG_ERROR("TPR: Topology generation %d of this file (version %d) is newer than the supported %d", generation, version, TPX_GENERATION_MAX);
        goto done;
    }

    const int32_t natoms = rd_int(&hdr);
    const int32_t ngtc   = rd_int(&hdr);
    if (version < tpxv_Pre96Version62) {
        rd_int(&hdr);
        rd_real(&hdr);
    }
    if (version >= tpxv_Pre96Version79) {
        rd_int(&hdr);                               // Free energy state
    }
    rd_real(&hdr);                                  // Lambda
    const bool has_ir  = rd_bool(&hdr);
    const bool has_top = rd_bool(&hdr);
    const bool has_x   = rd_bool(&hdr);
    const bool has_v   = rd_bool(&hdr);
    const bool has_f   = rd_bool(&hdr);
    const bool has_box = rd_bool(&hdr);

    if (!rd_ok(&hdr) || natoms < 0 || ngtc < 0) {
        MD_LOG_ERROR("TPR: Truncated or corrupt header");
        goto done;
    }
    if (!has_top) {
        MD_LOG_ERROR("TPR: The file has no topology");
        goto done;
    }

    data->file_version = version;
    data->file_generation = generation;
    data->double_precision = hdr.dbl;

    // ## Body
    tpr_reader_t body = hdr;
    if (version >= tpxv_AddSizeField && generation >= TPX_GENERATION_ADD_SIZE_FIELD) {
        const int64_t body_size = rd_int64(&hdr);
        if (body_size > 0 && (uint64_t)body_size * 4 == md_xdr_remaining(&hdr.xdr)) {
            // GROMACS 2020 betas wrote the body with every byte padded to 4. Nothing reads those.
            MD_LOG_ERROR("TPR: The file was written by a beta version of GROMACS 2020, which is not supported");
            goto done;
        }
        const uint8_t* body_ptr = (body_size >= 0 && (uint64_t)body_size <= md_xdr_remaining(&hdr.xdr)) ? md_xdr_take(&hdr.xdr, (size_t)body_size) : NULL;
        if (!body_ptr) {
            MD_LOG_ERROR("TPR: The file is truncated");
            goto done;
        }
        body.xdr = md_xdr_init(body_ptr, (size_t)body_size);
        body.in_memory = true;
    }

    if (has_box) {
        float box[9];
        rd_reals(&body, box, 9);
        md_memcpy(data->box, box, sizeof(box));
        data->has_box = true;
        if (version >= tpxv_Pre96Version51) skip_reals(&body, 9);  // Relative box
        skip_reals(&body, 9);                                       // Box velocity
        if (version < tpxv_Pre96Version56) skip_reals(&body, 9);
    }
    if (ngtc > 0) {
        if (version < tpxv_Pre96Version69) skip_reals(&body, (size_t)ngtc);
        skip_reals(&body, (size_t)ngtc);            // Legacy temperature coupling state
    }

    rd_mtop(&body, data, version_string, alloc, temp_alloc);
    if (!rd_ok(&body)) {
        MD_LOG_ERROR("TPR: Failed to read the topology, the file is truncated or corrupt");
        goto done;
    }
    if (data->num_atoms != (size_t)natoms) {
        MD_LOG_ERROR("TPR: The header says %d atoms, the topology %zu", natoms, data->num_atoms);
        goto done;
    }

    const size_t count = data->num_atoms * 3;
    if (has_x) {
        data->x = md_array_create(float, count, alloc);
        rd_reals(&body, data->x, count);
    }
    if (has_v) {
        data->v = md_array_create(float, count, alloc);
        rd_reals(&body, data->v, count);
    }
    if (has_f) {
        skip_reals(&body, count);
    }
    if (!rd_ok(&body)) {
        MD_LOG_ERROR("TPR: Failed to read the coordinates, the file is truncated");
        goto done;
    }

    // The simulation parameters start with the periodic boundary type. They are nice to have, not
    // needed, so a file that ends here or cannot be read further is still fine: what is read of them
    // is read from a copy of the cursor, and only kept when complete.
    if (has_ir && version >= tpxv_Pre96Version53) {
        tpr_reader_t ir = body;
        const int32_t pbc = rd_int(&ir);
        if (rd_ok(&ir) && pbc >= MD_TPR_PBC_XYZ && pbc <= MD_TPR_PBC_UNSET) {
            data->pbc = pbc;
        }
        rd_bool(&ir);                               // Periodic molecules
        if (version <= TPX_VERSION_IR_MAX) {
            rd_ir_nonbonded(&ir, &data->nonbonded);
        } else {
            MD_LOG_INFO("TPR: The simulation parameters of tpx version %d are newer than this reader knows (%d), the non-bonded settings are not read", version, TPX_VERSION_IR_MAX);
        }
    }

    result = true;

done:
    md_temp_end(temp);
    if (!result) {
        md_tpr_data_free(data, alloc);
    }
    return result;
}

bool md_tpr_data_parse_file(md_tpr_data_t* data, md_str_t filename, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);

    md_file_t file = {0};
    if (!md_file_open(&file, filename, MD_FILE_READ)) {
        MD_LOG_ERROR("TPR: Could not open file '" MD_STR_FMT "'", MD_STR_ARG(filename));
        return false;
    }

    bool result = false;
    const int64_t size = md_file_size(file);
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);

    void* buffer = size > 0 ? md_alloc(temp_alloc, (size_t)size) : NULL;
    if (!buffer) {
        MD_LOG_ERROR("TPR: File '" MD_STR_FMT "' is empty or too large", MD_STR_ARG(filename));
    } else if (md_file_read(file, buffer, (size_t)size) != (size_t)size) {
        MD_LOG_ERROR("TPR: Failed to read file '" MD_STR_FMT "'", MD_STR_ARG(filename));
    } else {
        result = md_tpr_data_parse_buffer(data, buffer, (size_t)size, alloc);
    }

    md_temp_end(temp);
    md_file_close(&file);
    return result;
}

void md_tpr_data_free(md_tpr_data_t* data, md_allocator_i* alloc) {
    MD_ASSERT(data);
    MD_ASSERT(alloc);
    for (size_t i = 0; i < md_array_size(data->moltypes); ++i) {
        md_array_free(data->moltypes[i].atoms, alloc);
        md_array_free(data->moltypes[i].residues, alloc);
        md_array_free(data->moltypes[i].bonds, alloc);
        md_array_free(data->moltypes[i].elastic_bonds, alloc);
        const md_tpr_moltype_t* mt = &data->moltypes[i];
        if (mt->excl_offset) {
            md_free(alloc, mt->excl, sizeof(uint32_t) * MD_MAX(mt->excl_offset[mt->num_atoms], 1));
            md_free(alloc, mt->excl_offset, sizeof(uint32_t) * (mt->num_atoms + 1));
        }
    }
    md_array_free(data->moltypes, alloc);
    md_array_free(data->molblocks, alloc);
    md_array_free(data->intermolecular_bonds, alloc);
    md_array_free(data->intermolecular_elastic_bonds, alloc);
    md_array_free(data->lj, alloc);
    for (int i = 0; i < MD_TPR_GROUP_TYPE_COUNT; ++i) {
        md_array_free(data->groups[i].name_idx, alloc);
        md_array_free(data->groups[i].atom_group, alloc);
    }
    md_array_free(data->group_names, alloc);
    md_array_free(data->x, alloc);
    md_array_free(data->v, alloc);
    if (data->str_data) {
        md_free(alloc, data->str_data, data->str_size);
    }
    md_memset(data, 0, sizeof(md_tpr_data_t));
    data->pbc = MD_TPR_PBC_UNSET;
}

bool md_tpr_atoms_excluded(const md_tpr_data_t* data, size_t atom_a, size_t atom_b) {
    if (!data || atom_a >= data->num_atoms || atom_b >= data->num_atoms) return false;
    if (atom_a == atom_b) return true;
    // The molecule of atom_a
    size_t offset = 0;
    for (size_t b = 0; b < data->num_molblocks; ++b) {
        const md_tpr_molblock_t* mb = &data->molblocks[b];
        const md_tpr_moltype_t* mt = &data->moltypes[mb->moltype];
        const size_t block_atoms = (size_t)mb->nmol * mt->num_atoms;
        if (atom_a < offset + block_atoms) {
            if (!mt->excl_offset || mt->num_atoms == 0) return false;
            const size_t mol_beg = offset + (atom_a - offset) / mt->num_atoms * mt->num_atoms;
            if (atom_b < mol_beg || atom_b >= mol_beg + mt->num_atoms) return false;
            const uint32_t la = (uint32_t)(atom_a - mol_beg);
            const uint32_t lb = (uint32_t)(atom_b - mol_beg);
            uint32_t lo = mt->excl_offset[la];
            uint32_t hi = mt->excl_offset[la + 1];
            while (lo < hi) {
                const uint32_t mid = (lo + hi) / 2;
                if (mt->excl[mid] == lb) return true;
                if (mt->excl[mid] < lb) lo = mid + 1; else hi = mid;
            }
            return false;
        }
        offset += block_atoms;
    }
    return false;
}

// ### SYSTEM ###

float md_tpr_lj_vdw_radius(md_tpr_lj_t lj) {
    if (!(lj.c6 > 0.0f) || !(lj.c12 > 0.0f)) {
        return 0.0f;
    }
    // sigma = (c12/c6)^(1/6), the potential minimum is at r_min = 2^(1/6) sigma, and the van der
    // Waals radius is half of that: the distance two identical particles keep to each other
    const double sigma = pow((double)lj.c12 / (double)lj.c6, 1.0 / 6.0);
    return (float)(0.5 * pow(2.0, 1.0 / 6.0) * sigma * 10.0);   // nm -> Ångström
}

// Whether a mass is what an atom of element z weighs in an atomistic force field: the element
// itself, a united atom carrying up to three hydrogens (four for carbon: GROMOS' CH4), or a heavy
// atom that gave hydrogens mass under hydrogen mass repartitioning. A hydrogen may be heavier,
// by repartitioning or as deuterium. The tolerance is tight on purpose: Martini beads of 36, 54
// and 72 must not pass for anything.
static bool tpr_mass_fits_element(md_atomic_number_t z, float mass) {
    if (z == 0 || !(mass > 0.0f)) return false;
    const float m_h = 1.008f;
    const float tol = 0.05f;
    if (z == MD_Z_H) {
        for (int k = 1; k <= 4; ++k) {
            if (fabsf(mass - k * m_h) < tol) return true;
        }
        return false;
    }
    const float m_z = md_atomic_number_mass(z);
    const int max_h = (z == MD_Z_C) ? 4 : 3;
    for (int k = 0; k <= max_h; ++k) {
        if (fabsf(mass - (m_z + k * m_h)) < tol) return true;
    }
    for (int k = 1; k <= 3; ++k) {
        if (fabsf(mass - (m_z - k * 2.0f * m_h)) < tol) return true;
    }
    return false;
}

// The element of a particle the topology gives no atomic number for (-1: its [atomtypes] entry has
// no at.num, typical of hand written ligand parameters). The name says which element is meant and
// the mass has to agree with it; failing that, a mass that is exactly an element's. Zero when
// neither holds, which is what a coarse grained bead gives.
static md_atomic_number_t tpr_infer_atomic_number(md_str_t name, md_str_t res_name, size_t res_size, float mass) {
    const md_atomic_number_t z_label = md_atomic_number_infer_from_label(name, res_name, res_size);
    if (tpr_mass_fits_element(z_label, mass)) {
        return z_label;
    }
    return md_atomic_number_infer_from_mass(mass);
}

// The groups of every type the simulation used, with their roles. A type which is one group of every atom named 'rest' is
// one the mdp did not name groups for, and adds nothing.
static void tpr_system_add_groups(md_system_t* sys, const md_tpr_data_t* data) {
    MD_STATIC_ASSERT((int)MD_TPR_GROUP_TYPE_COUNT == (int)MD_GROUP_ROLE_COUNT, "A role for each group type, in the same order");
    const size_t N = data->num_atoms;
    if (!N || N > UINT32_MAX) return;
    md_allocator_i* heap = md_get_heap_allocator();

    for (int t = 0; t < MD_TPR_GROUP_TYPE_COUNT; ++t) {
        const md_tpr_groups_t* g = &data->groups[t];
        if (g->count == 0) continue;
        if (g->count == 1 && md_str_eq(data->group_names[g->name_idx[0]], MD_STR_LIT("rest"))) continue;

        // Where each group's atoms begin and end, so each is built over its own span only
        uint32_t beg[256], end[256];
        for (size_t k = 0; k < g->count; ++k) { beg[k] = UINT32_MAX; end[k] = 0; }
        if (g->atom_group) {
            for (uint32_t a = 0; a < (uint32_t)N; ++a) {
                const uint8_t k = g->atom_group[a];
                if (k >= g->count) continue;        // In none
                if (a < beg[k]) beg[k] = a;
                end[k] = a + 1;
            }
        } else {
            beg[0] = 0;
            end[0] = (uint32_t)N;
        }

        uint32_t idx[256];
        size_t num_idx = 0;
        for (size_t k = 0; k < g->count; ++k) {
            md_bitset_t atoms = md_bitset_empty_set();
            uint64_t* words = NULL;
            size_t num_words = 0;
            if (beg[k] < end[k]) {
                if (!g->atom_group) {
                    atoms = md_bitset_range(beg[k], end[k]);
                } else {
                    const uint32_t base = beg[k] & ~63u;
                    num_words = ((size_t)end[k] - base + 63) / 64;
                    words = md_alloc(heap, num_words * sizeof(uint64_t));
                    md_memset(words, 0, num_words * sizeof(uint64_t));
                    for (uint32_t a = beg[k]; a < end[k]; ++a) {
                        if (g->atom_group[a] == k) words[(a - base) >> 6] |= 1ull << ((a - base) & 63);
                    }
                    atoms = md_bitset_from_words(words, num_words, base, heap);
                }
            }
            // An empty group is kept: its place in the order is what an energy file names the pairs by
            idx[num_idx++] = (uint32_t)md_system_group_add(sys, data->group_names[g->name_idx[k]], atoms, MD_GROUP_ORIGIN_GIVEN);
            md_bitset_free(&atoms, heap);
            if (words) md_free(heap, words, num_words * sizeof(uint64_t));
        }
        md_system_group_set_role(sys, (md_group_role_t)t, idx, num_idx);
    }
}

// ### NON-BONDED ###
// The non-bonded interactions of the simulation, as md_nonbonded.h evaluates them

bool md_tpr_nb_potential_init(md_nb_potential_t* pot, const md_tpr_data_t* tpr) {
    if (!pot || !tpr) return false;
    md_memset(pot, 0, sizeof(md_nb_potential_t));
    const md_tpr_nonbonded_t* nb = &tpr->nonbonded;
    if (!nb->valid) {
        MD_LOG_INFO("Non-bonded potential: the tpr has no readable simulation parameters");
        return false;
    }
    if (!tpr->nb_is_lj) {
        MD_LOG_INFO("Non-bonded potential: the force field is not Lennard-Jones");
        return false;
    }
    if (tpr->repulsion_power != 12.0) {
        MD_LOG_INFO("Non-bonded potential: a repulsion of r^-%g is not supported", tpr->repulsion_power);
        return false;
    }
    const bool verlet = nb->cutoff_scheme == MD_TPR_CUTOFF_SCHEME_VERLET;

    md_nb_desc_t desc = {
        .lj_cutoff = nb->rvdw,
        .lj_switch = nb->rvdw_switch,
        .coulomb_cutoff = nb->rcoulomb,
        .epsilon_r = nb->epsilon_r,
        .epsilon_rf = nb->epsilon_rf,
        .ewald_rtol = nb->ewald_rtol,
    };

    // The modifier as mdrun applies it. Before the Verlet scheme had modifiers, the default meant a shift for
    // Verlet and nothing for the group scheme.
    #define MAP_MODIFIER(out, in)                                                                       \
        switch (in) {                                                                                   \
        case MD_TPR_MODIFIER_POT_SHIFT_VERLET_UNSUPPORTED: out = verlet ? MD_NB_MODIFIER_POT_SHIFT : MD_NB_MODIFIER_NONE; break; \
        case MD_TPR_MODIFIER_POT_SHIFT:    out = MD_NB_MODIFIER_POT_SHIFT; break;                      \
        case MD_TPR_MODIFIER_NONE:                                                                      \
        case MD_TPR_MODIFIER_EXACT_CUTOFF: out = MD_NB_MODIFIER_NONE; break;                           \
        case MD_TPR_MODIFIER_POT_SWITCH:   out = MD_NB_MODIFIER_POT_SWITCH; break;                     \
        case MD_TPR_MODIFIER_FORCE_SWITCH: out = MD_NB_MODIFIER_FORCE_SWITCH; break;                   \
        default: MD_LOG_ERROR("Non-bonded potential: unknown modifier %d", (int)(in)); return false;    \
        }

    switch (nb->vdw_type) {
    case MD_TPR_VDW_CUT:
        MAP_MODIFIER(desc.lj_modifier, nb->vdw_modifier);
        break;
    case MD_TPR_VDW_SWITCH:     // Group scheme: what grompp turns into a potential switch for Verlet
        desc.lj_modifier = MD_NB_MODIFIER_POT_SWITCH;
        break;
    case MD_TPR_VDW_SHIFT:      // Group scheme: what grompp turns into a force switch for Verlet
        desc.lj_modifier = MD_NB_MODIFIER_FORCE_SWITCH;
        break;
    case MD_TPR_VDW_PME:
        MD_LOG_INFO("Non-bonded potential: LJ-PME is not a sum over pairs (its grid part is not modelled)");
        return false;
    case MD_TPR_VDW_USER:
        MD_LOG_INFO("Non-bonded potential: tabulated Lennard-Jones, the tables are not part of the tpr");
        return false;
    default:
        MD_LOG_INFO("Non-bonded potential: van der Waals type %d is not supported", (int)nb->vdw_type);
        return false;
    }

    md_nb_modifier_t coulomb_modifier = MD_NB_MODIFIER_NONE;
    MAP_MODIFIER(coulomb_modifier, nb->coulomb_modifier);
    #undef MAP_MODIFIER
    desc.coulomb_modifier = coulomb_modifier;

    switch (nb->coulomb_type) {
    case MD_TPR_COULOMB_CUT:
        desc.coulomb = MD_NB_COULOMB_CUTOFF;
        if (!verlet) desc.coulomb_modifier = MD_NB_MODIFIER_NONE;
        break;
    case MD_TPR_COULOMB_RF:
        desc.coulomb = MD_NB_COULOMB_REACTION_FIELD;
        break;
    case MD_TPR_COULOMB_PME:
    case MD_TPR_COULOMB_EWALD:
    case MD_TPR_COULOMB_P3M_AD:
        desc.coulomb = MD_NB_COULOMB_EWALD;
        break;
    default:
        MD_LOG_INFO("Non-bonded potential: Coulomb type %d is not supported", (int)nb->coulomb_type);
        return false;
    }
    if (desc.coulomb_modifier != MD_NB_MODIFIER_NONE && desc.coulomb_modifier != MD_NB_MODIFIER_POT_SHIFT) {
        MD_LOG_INFO("Non-bonded potential: switched Coulomb is not supported");
        return false;
    }

    return md_nb_potential_init(pot, &desc);
}

bool md_tpr_nb_forcefield_init(md_nb_forcefield_t* ff, const md_tpr_data_t* tpr, md_allocator_i* alloc) {
    if (!ff || !tpr || !alloc) return false;
    md_memset(ff, 0, sizeof(md_nb_forcefield_t));
    if (!md_tpr_nb_potential_init(&ff->potential, tpr)) return false;
    if (tpr->num_atoms > UINT32_MAX - 1) return false;

    const size_t T = tpr->num_nb_types, N = tpr->num_atoms, M = tpr->num_moltypes;
    for (size_t t = 0; t < M; ++t) {
        if (tpr->moltypes[t].excl_unknown) {
            MD_LOG_INFO("Non-bonded potential: the exclusions of the system are not known");
            return false;
        }
    }
    ff->alloc = alloc;
    ff->num_types = T;
    ff->num_atoms = N;
    ff->num_mol_types = M;
    ff->c6  = md_alloc(alloc, sizeof(float) * MD_MAX(T * T, 1));
    ff->c12 = md_alloc(alloc, sizeof(float) * MD_MAX(T * T, 1));
    for (size_t i = 0; i < T * T; ++i) {
        ff->c6[i]  = tpr->lj[i].c6;
        ff->c12[i] = tpr->lj[i].c12;
    }

    // Exclusions of the molecule types, concatenated
    ff->off_base  = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(M, 1));
    ff->excl_base = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(M, 1));
    size_t num_off = 0, num_excl = 0;
    for (size_t t = 0; t < M; ++t) {
        const md_tpr_moltype_t* mt = &tpr->moltypes[t];
        if (mt->excl_offset) {
            num_off  += mt->num_atoms + 1;
            num_excl += mt->excl_offset[mt->num_atoms];
        }
    }
    ff->excl_off_count = num_off;
    ff->excl_count = num_excl;
    ff->excl_off = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(num_off, 1));
    ff->excl     = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(num_excl, 1));
    num_off = num_excl = 0;
    for (size_t t = 0; t < M; ++t) {
        const md_tpr_moltype_t* mt = &tpr->moltypes[t];
        if (!mt->excl_offset) {
            ff->off_base[t] = UINT32_MAX;
            ff->excl_base[t] = 0;
            continue;
        }
        ff->off_base[t] = (uint32_t)num_off;
        ff->excl_base[t] = (uint32_t)num_excl;
        md_memcpy(ff->excl_off + num_off, mt->excl_offset, sizeof(uint32_t) * (mt->num_atoms + 1));
        md_memcpy(ff->excl + num_excl, mt->excl, sizeof(uint32_t) * mt->excl_offset[mt->num_atoms]);
        num_off  += mt->num_atoms + 1;
        num_excl += mt->excl_offset[mt->num_atoms];
    }

    ff->type     = md_alloc(alloc, sizeof(uint16_t) * MD_MAX(N, 1));
    ff->charge   = md_alloc(alloc, sizeof(float)    * MD_MAX(N, 1));
    ff->mol_beg  = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(N, 1));
    ff->mol_type = md_alloc(alloc, sizeof(uint32_t) * MD_MAX(N, 1));
    size_t n = 0;
    for (size_t b = 0; b < tpr->num_molblocks; ++b) {
        const uint32_t t = (uint32_t)tpr->molblocks[b].moltype;
        const md_tpr_moltype_t* mt = &tpr->moltypes[t];
        for (int32_t m = 0; m < tpr->molblocks[b].nmol; ++m) {
            const uint32_t beg = (uint32_t)n;
            for (size_t a = 0; a < mt->num_atoms && n < N; ++a, ++n) {
                ff->type[n]     = mt->atoms[a].type_idx;
                ff->charge[n]   = mt->atoms[a].charge;
                ff->mol_beg[n]  = beg;
                ff->mol_type[n] = t;
            }
        }
    }
    if (n != N) {
        md_nb_forcefield_free(ff);
        return false;
    }
    return true;
}

bool md_tpr_system_init_from_data(md_system_t* sys, md_system_state_t* state, const md_tpr_data_t* data) {
    MD_ASSERT(sys);
    MD_ASSERT(state);
    MD_ASSERT(data);

    if (!sys->alloc) {
        MD_LOG_ERROR("System allocator not set");
        return false;
    }
    if (!state->alloc) {
        MD_LOG_ERROR("State allocator not set");
        return false;
    }

    md_system_reset(sys);
    const size_t num_atoms = data->num_atoms;
    md_system_state_init(state, num_atoms);
    if (num_atoms == 0) {
        MD_LOG_ERROR("TPR: The system has no atoms");
        return false;
    }

    md_allocator_i* alloc = sys->alloc;
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);

    // ## Residue numbering, as gmx does it when writing out the whole system: molecules of at most
    // max_renum residues are numbered consecutively after the highest number any other molecule uses
    // (see gmx_mtop_t::finalize). A single molecule keeps its own numbers.
    const int32_t max_renum = (data->num_molblocks == 1 && data->molblocks[0].nmol == 1) ? 0 : 1;
    int32_t next_renum = 0;
    for (size_t t = 0; t < data->num_moltypes; ++t) {
        const md_tpr_moltype_t* mt = &data->moltypes[t];
        if ((int64_t)mt->num_residues > max_renum) {
            for (size_t r = 0; r < mt->num_residues; ++r) {
                next_renum = MD_MAX(next_renum, mt->residues[r].nr);
            }
        }
    }
    next_renum += 1;

    // ## Particle types, resolved once per molecule type atom
    // A type is everything the topology says about a particle that is not per atom: its name, element,
    // force field type, mass and particle type. Atoms sharing all of those share a type, so the type
    // carries the mass exactly and no per atom copy of it is needed.
    //   - Element and radius from the atomic number when the topology has one, or when it can be
    //     inferred from the name and mass (see Elements below).
    //   - Otherwise the particle is a coarse grained bead (or a massless virtual site): no element, and
    //     a radius from the Lennard-Jones parameters of its non-bonded type when it has any.
    // The predefined bead tables then add what they know about the beads (backbone, side chain...).
    const size_t capacity = MD_ROUND_UP(num_atoms, 16);
    md_array_resize(sys->atom.type_idx, capacity, alloc);
    md_memset(sys->atom.type_idx, 0, capacity * sizeof(md_particle_type_idx_t));

    sys->atom.type.count = 0;
    md_particle_type_find_or_add(&sys->atom.type, MD_STR_LIT("Unk"), 0, 0.0f, 0.0f, 0, 0, alloc);

    // ### Elements
    // An atom without an atomic number is either a coarse grained bead or an atom whose type was
    // written without one - a ligand's hand written [atomtypes] in an otherwise atomistic topology.
    // Its element is inferred from its name and mass, but the inferences are only trusted when atoms
    // with an element, given or inferred, make up most of the system. A Martini system would
    // otherwise gain a chlorine: its CL bead has chlorine's name and mass.
    md_atomic_number_t** moltype_z = md_temp_alloc_array(temp, md_atomic_number_t*, data->num_moltypes + 1);
    bool** moltype_inferred = md_temp_alloc_array(temp, bool*, data->num_moltypes + 1);
    {
        size_t num_real = 0;        // Particles that are not virtual sites
        size_t num_known = 0;       // ... with an atomic number from the topology
        size_t num_inferred = 0;    // ... with one inferred here
        size_t num_types_inferred = 0;
        size_t* mt_counts = md_temp_alloc_array(temp, size_t, 3 * (data->num_moltypes + 1));
        md_memset(mt_counts, 0, 3 * (data->num_moltypes + 1) * sizeof(size_t));

        // What an inference gives, by what it is of: once per molecule type atom is once per atom where every molecule
        // is a type of its own (as many coarse grained systems are written), and the same few names and masses then make
        // up millions of atoms. By the names' views of the symbol table (the same name, the same view; the length too, as
        // an empty name's view is where the next name begins) and the residue's size and the mass.
        md_hashmap32_t inferred = { .allocator = md_temp_allocator(temp) };

        for (size_t t = 0; t < data->num_moltypes; ++t) {
            const md_tpr_moltype_t* mt = &data->moltypes[t];
            moltype_z[t] = md_temp_alloc_array(temp, md_atomic_number_t, mt->num_atoms + 1);
            moltype_inferred[t] = md_temp_alloc_array(temp, bool, mt->num_atoms + 1);
            md_memset(moltype_inferred[t], 0, (mt->num_atoms + 1) * sizeof(bool));

            uint32_t* res_size = md_temp_alloc_array(temp, uint32_t, mt->num_residues + 1);
            md_memset(res_size, 0, (mt->num_residues + 1) * sizeof(uint32_t));
            for (size_t i = 0; i < mt->num_atoms; ++i) {
                res_size[mt->atoms[i].residue] += 1;
            }

            size_t* counts = &mt_counts[3 * t];
            for (size_t i = 0; i < mt->num_atoms; ++i) {
                const md_tpr_atom_t* atom = &mt->atoms[i];
                md_atomic_number_t z = (atom->atomic_number > 0 && atom->atomic_number < 119) ? (md_atomic_number_t)atom->atomic_number : 0;
                if (atom->ptype == MD_TPR_PTYPE_VSITE) {
                    moltype_z[t][i] = z;
                    continue;
                }
                counts[0] += 1;
                if (z) {
                    counts[1] += 1;
                } else if (atom->ptype == MD_TPR_PTYPE_ATOM) {
                    const md_tpr_residue_t* res = &mt->residues[atom->residue];
                    const struct {
                        const char* name;
                        const char* res_name;
                        uint32_t name_len, res_name_len, res_size;
                        float mass;
                    } of = { atom->name.ptr, res->name.ptr, (uint32_t)atom->name.len, (uint32_t)res->name.len, res_size[atom->residue], atom->mass };
                    const uint64_t key = md_hash64(&of, sizeof(of), 0);
                    const uint32_t* known = md_hashmap_get(&inferred, key);
                    if (known) {
                        z = (md_atomic_number_t)*known;
                    } else {
                        z = tpr_infer_atomic_number(atom->name, res->name, res_size[atom->residue], atom->mass);
                        md_hashmap_add(&inferred, key, (uint32_t)z);
                    }
                    if (z) {
                        counts[2] += 1;
                        moltype_inferred[t][i] = true;
                    }
                }
                moltype_z[t][i] = z;
            }
        }

        for (size_t b = 0; b < data->num_molblocks; ++b) {
            const md_tpr_molblock_t* mb = &data->molblocks[b];
            const size_t* counts = &mt_counts[3 * mb->moltype];
            num_real     += (size_t)mb->nmol * counts[0];
            num_known    += (size_t)mb->nmol * counts[1];
            num_inferred += (size_t)mb->nmol * counts[2];
        }

        const bool trust_inferred = num_inferred > 0 && 2 * (num_known + num_inferred) > num_real;
        for (size_t t = 0; t < data->num_moltypes; ++t) {
            const md_tpr_moltype_t* mt = &data->moltypes[t];
            for (size_t i = 0; i < mt->num_atoms; ++i) {
                if (moltype_inferred[t][i]) {
                    if (!trust_inferred) moltype_z[t][i] = 0;
                    num_types_inferred += trust_inferred;
                }
            }
        }
        if (trust_inferred) {
            MD_LOG_INFO("TPR: %zu atoms (%zu molecule type atoms) have no atomic number in the topology, their elements were inferred from names and masses", num_inferred, num_types_inferred);
        }
    }

    md_hashmap32_t type_map = { .allocator = md_temp_allocator(temp) };
    bool names_cut = false;     // A name past the 8 characters of a md_name8_t, or a type past the 16 of a md_name16_t
    md_particle_type_idx_t** moltype_type = md_temp_alloc_array(temp, md_particle_type_idx_t*, data->num_moltypes + 1);
    for (size_t t = 0; t < data->num_moltypes; ++t) {
        const md_tpr_moltype_t* mt = &data->moltypes[t];
        moltype_type[t] = md_temp_alloc_array(temp, md_particle_type_idx_t, mt->num_atoms + 1);
        for (size_t i = 0; i < mt->num_atoms; ++i) {
            const md_tpr_atom_t* atom = &mt->atoms[i];
            const md_atomic_number_t z = moltype_z[t][i];

            const struct {
                uint32_t nb_type;
                float    mass;
                uint32_t z;
                uint32_t ptype;
            } key_data = { atom->type_idx, atom->mass, z, atom->ptype };
            const uint64_t key = md_hash64_str(atom->name, md_hash64_str(atom->type, md_hash64(&key_data, sizeof(key_data), 0)));

            const uint32_t* cached = md_hashmap_get(&type_map, key);
            if (cached) {
                moltype_type[t][i] = (md_particle_type_idx_t)*cached;
                continue;
            }

            float radius = 0.0f;
            uint32_t color = 0;
            md_particle_kind_t kind = MD_PARTICLE_ATOM;
            if (z) {
                radius = md_atomic_number_vdw_radius(z);
                color  = md_atomic_number_cpk_color(z);
            } else {
                const float lj_radius = md_tpr_lj_vdw_radius(md_tpr_lj_pair(data, atom->type_idx, atom->type_idx));
                radius = lj_radius > 0.0f ? lj_radius : md_atomic_number_vdw_radius(0);
                // A virtual site without Lennard-Jones is a charge site (TIP4P's M), not a bead
                if (atom->ptype != MD_TPR_PTYPE_VSITE || lj_radius > 0.0f) {
                    kind = MD_PARTICLE_BEAD;
                } else {
                    kind = MD_PARTICLE_VIRTUAL_SITE;
                    radius = 0.0f;
                }
            }
            const md_particle_type_flags_t flags = md_particle_type_flags_set_particle_kind(MD_PARTICLE_TYPE_FLAG_NONE, kind);

            const md_particle_type_idx_t type = md_particle_type_add(&sys->atom.type, atom->name, atom->type, z, atom->mass, radius, color, flags, alloc);
            names_cut |= atom->name.len > sizeof(md_name8_t) || atom->type.len > sizeof(md_name16_t);

            md_hashmap_add(&type_map, key, (uint32_t)type);
            moltype_type[t][i] = type;
        }
    }
    if (names_cut) {
        MD_LOG_INFO("TPR: atom names longer than 8 characters, or force field types longer than 16, are shown cut short; the types stay apart");
    }

    // ## Atoms, residues, and the molecules as instances of their molecule types. What the molecules are made of (their
    // parts and the kinds of these) is inferred from the residues once they are classified.
    float* charge = md_temp_alloc_array(temp, float, num_atoms);
    md_molecule_type_idx_t* moltype_mol_type = md_temp_alloc_array(temp, md_molecule_type_idx_t, data->num_moltypes + 1);
    for (size_t t = 0; t < data->num_moltypes; ++t) moltype_mol_type[t] = -1;

    size_t ai = 0;
    for (size_t b = 0; b < data->num_molblocks; ++b) {
        const md_tpr_molblock_t* mb = &data->molblocks[b];
        const md_tpr_moltype_t* mt = &data->moltypes[mb->moltype];
        const bool renumber = (int64_t)mt->num_residues <= max_renum;
        if (mb->nmol <= 0 || mt->num_atoms == 0) continue;

        if (moltype_mol_type[mb->moltype] == -1) {
            moltype_mol_type[mb->moltype] = md_molecule_type_data_push(&sys->instance.mol_type, mt->name, MD_MOLECULE_TYPE_FLAG_NONE, alloc);
        }

        for (int32_t m = 0; m < mb->nmol; ++m) {
            md_array_push(sys->instance.id, (md_name8_t){0}, alloc);
            md_array_push(sys->instance.auth_id, (md_name8_t){0}, alloc);
            md_array_push(sys->instance.res_offset, (uint32_t)sys->residue.count, alloc);
            md_array_push(sys->instance.part_type_idx, -1, alloc);
            md_array_push(sys->instance.mol_type_idx, moltype_mol_type[mb->moltype], alloc);
            sys->instance.count += 1;

            int32_t prev_res = -1;
            for (size_t i = 0; i < mt->num_atoms; ++i, ++ai) {
                const md_tpr_atom_t* atom = &mt->atoms[i];
                if (atom->residue != prev_res) {
                    const md_tpr_residue_t* res = &mt->residues[atom->residue];
                    const md_sequence_id_t seq_id = renumber ? next_renum + m * (int32_t)mt->num_residues + atom->residue : res->nr;
                    md_array_push(sys->residue.atom_offset, (uint32_t)ai, alloc);
                    md_array_push(sys->residue.name, md_name8_make(res->name), alloc);
                    md_array_push(sys->residue.seq_id, seq_id, alloc);
                    sys->residue.count += 1;
                    prev_res = atom->residue;
                }

                sys->atom.type_idx[ai] = moltype_type[mb->moltype][i];
                charge[ai] = atom->charge;
            }
        }
        if (renumber) {
            next_renum += mb->nmol * (int32_t)mt->num_residues;
        }
    }
    MD_ASSERT(ai == num_atoms);
    md_array_push(sys->residue.atom_offset, (uint32_t)num_atoms, alloc);    // Final sentinel
    if (sys->instance.count) {
        md_array_push(sys->instance.res_offset, (uint32_t)sys->residue.count, alloc);     // Final sentinel
    }
    sys->atom.count = num_atoms;

    md_system_augment_particle_types(sys);

    // ## Coordinates, nm -> Ångström
    if (data->x) {
        for (size_t i = 0; i < num_atoms; ++i) {
            state->xyz[i] = md_float3_set(data->x[i * 3 + 0] * 10.0f, data->x[i * 3 + 1] * 10.0f, data->x[i * 3 + 2] * 10.0f);
        }
    } else {
        MD_LOG_INFO("TPR: The file has no coordinates");
    }

    if (data->has_box && data->pbc != MD_TPR_PBC_NO) {
        float box[3][3];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                box[i][j] = data->box[i][j] * 10.0f;
            }
        }
        state->unitcell = md_unitcell_from_matrix_float(MD_AS_CONST_MAT3(box));
    }
    state->num_atoms = num_atoms;

    // ## Bonds, laid out per molecule: its bonds, then its elastic bonds. Then those between molecules.
    {
        size_t count = data->num_intermolecular_bonds + data->num_intermolecular_elastic_bonds;
        for (size_t b = 0; b < data->num_molblocks; ++b) {
            const md_tpr_moltype_t* mt = &data->moltypes[data->molblocks[b].moltype];
            count += (size_t)data->molblocks[b].nmol * (mt->num_bonds + mt->num_elastic_bonds);
        }
        md_bond_list_t* given = &sys->given_bond;
        md_array_resize(given->pairs, count, sys->alloc);
        md_array_resize(given->flags, count, sys->alloc);

        const md_bond_flags_t flags = md_bond_flags_set_origin(MD_BOND_FLAG_NONE, MD_BOND_ORIGIN_TOPOLOGY);
        const md_bond_flags_t elastic_flags = md_bond_flags_set_kind(flags, MD_BOND_KIND_ELASTIC);
        size_t bi = 0;
        md_atom_idx_t offset = 0;
        for (size_t b = 0; b < data->num_molblocks; ++b) {
            const md_tpr_moltype_t* mt = &data->moltypes[data->molblocks[b].moltype];
            for (int32_t m = 0; m < data->molblocks[b].nmol; ++m) {
                for (size_t k = 0; k < mt->num_bonds; ++k, ++bi) {
                    given->pairs[bi].idx[0] = offset + mt->bonds[k].idx[0];
                    given->pairs[bi].idx[1] = offset + mt->bonds[k].idx[1];
                    given->flags[bi] = flags;
                }
                for (size_t k = 0; k < mt->num_elastic_bonds; ++k, ++bi) {
                    given->pairs[bi].idx[0] = offset + mt->elastic_bonds[k].idx[0];
                    given->pairs[bi].idx[1] = offset + mt->elastic_bonds[k].idx[1];
                    given->flags[bi] = elastic_flags;
                }
                offset += (md_atom_idx_t)mt->num_atoms;
            }
        }
        for (size_t k = 0; k < data->num_intermolecular_bonds; ++k, ++bi) {
            given->pairs[bi] = data->intermolecular_bonds[k];
            given->flags[bi] = flags;
        }
        for (size_t k = 0; k < data->num_intermolecular_elastic_bonds; ++k, ++bi) {
            given->pairs[bi] = data->intermolecular_elastic_bonds[k];
            given->flags[bi] = elastic_flags;
        }
        MD_ASSERT(bi == count);

        // A charge site is tied to the atom it is built from by its construction, not by a bond: no bond, the
        // same as when the system is read from coordinates. md_molecule_infer keeps it with its
        // molecule. Sites that interact (coarse grained beads) keep theirs.
        // Of the types first: a system of no charge sites (most) keeps every bond, without a look at each
        bool any_site = false;
        for (size_t t = 0; t < sys->atom.type.count && !any_site; ++t) {
            any_site = md_particle_type_particle_kind(&sys->atom.type, t) == MD_PARTICLE_VIRTUAL_SITE;
        }
        size_t kept = any_site ? 0 : count;
        for (size_t k = 0; any_site && k < count; ++k) {
            const md_atom_pair_t pair = given->pairs[k];
            if (md_atom_particle_kind(&sys->atom, pair.idx[0]) == MD_PARTICLE_VIRTUAL_SITE ||
                md_atom_particle_kind(&sys->atom, pair.idx[1]) == MD_PARTICLE_VIRTUAL_SITE) continue;
            given->pairs[kept] = pair;
            given->flags[kept] = given->flags[k];
            kept += 1;
        }
        md_array_shrink(given->pairs, kept);
        md_array_shrink(given->flags, kept);
        // The topology is of every atom: they have its bonds and no others (an elastic network written as plain bonds
        // is told by md_system_infer)
        md_system_set_bonds_complete(sys);
    }

    // ## Attributes
    md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/charge"), md_unit_elementary_charge(), 1, charge, num_atoms);
    if (data->v) {
        md_attributes_publish_atom_column(&sys->attributes, MD_STR_LIT("atom/velocity"), md_unit_div(md_unit_nanometer(), md_unit_picosecond()), 3, data->v, num_atoms);
    }

    if (!md_str_empty(data->name)) {
        sys->description = md_alloc_str(alloc, data->name);
    }

    // ## Groups
    tpr_system_add_groups(sys, data);

    // ## Non-bonded force field, when its interactions can be evaluated pair by pair
    {
        md_nb_forcefield_t* ff = md_alloc(alloc, sizeof(md_nb_forcefield_t));
        if (md_tpr_nb_forcefield_init(ff, data, alloc)) {
            sys->nonbonded = ff;
        } else {
            md_free(alloc, ff, sizeof(md_nb_forcefield_t));
        }
    }

    md_temp_end(temp);
    return true;
}

bool md_tpr_system_init_from_file(md_system_t* sys, md_system_state_t* state, md_str_t filename, const md_load_desc_t* desc) {
    (void)desc;
    MD_ASSERT(sys);
    md_temp_scope_t temp = md_temp_begin_avoid(sys->alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp);

    md_tpr_data_t data = {0};
    const bool result = md_tpr_data_parse_file(&data, filename, temp_alloc) && md_tpr_system_init_from_data(sys, state, &data);

    md_temp_end(temp);
    return result;
}
