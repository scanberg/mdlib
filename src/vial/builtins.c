// The names VIAL gives a script before it binds any: the built-in functions, the selectors, the predefined sets, the
// properties that exist only after a dot, and the kinds a parameter may be annotated with. Their signatures and type
// rules arrive with the steps of the checker that use them; this table is what name resolution needs.

#include "builtins.h"

#include <core/md_common.h>

#include <string.h>

#include <stdio.h>

#define F   VIAL_BUILTIN_FUNC
#define SEL (VIAL_BUILTIN_FUNC | VIAL_BUILTIN_SELECTOR | VIAL_BUILTIN_VALUE)
#define SET VIAL_BUILTIN_VALUE
#define PR  VIAL_BUILTIN_PROPERTY
#define K   VIAL_BUILTIN_KIND

static const char* const backbone_angles[] = {"phi", "psi", "omega", NULL};

// ### PARAMETERS ###
// Each form's parameters, in the order a call gives them. Forms of one shape share a list.

#define W   VX_KIND_WHOLE
#define PT  VX_KIND_POINT
#define PTS VX_KIND_POINTS
#define ST  VX_KIND_SET
#define FL  VX_KIND_FLOAT
#define LEN VIAL_ARG_LENGTH
#define RES VIAL_ARG_RESULT
#define REQ(n, k)           {n, k, true, 0, NULL, NULL}
#define REQU(n, k, u)       {n, k, true, u, NULL, NULL}
#define OPT(n, k, d)        {n, k, false, 0, NULL, d}
#define OPTU(n, k, u, d)    {n, k, false, u, NULL, d}

typedef vx_param_t P;
static const P p_s[]         = {REQ("s", W)};
static const P p_x[]         = {REQ("x", W)};
static const P p_a[]         = {REQ("a", W)};
static const P p_m[]         = {REQ("m", W)};
static const P p_n[]         = {REQ("n", W)};
static const P p_weight[]    = {REQ("p", W), OPT("weights", W, "'mass'")};
static const P p_com[]       = {REQU("s", PTS, LEN), OPT("weights", W, "'mass'")};
static const P p_two_points[] = {REQ("a", PT), REQ("b", PT)};
static const P p_angle[]     = {REQ("a", PT), REQ("b", PT), REQ("c", PT)};
static const P p_dihedral[]  = {REQ("a", PT), REQ("b", PT), REQ("c", PT), REQ("d", PT)};
static const P p_points1[]   = {REQ("points", W)};
static const P p_r_set[]     = {REQ("r", ST)};
static const P p_contacts[]  = {REQ("a", W), OPT("b", W, "None"), OPTU("surface_distance", W, LEN, "1.0"), OPTU("cutoff", W, LEN, "None"),
                                OPT("bond_separation", W, "4")};
static const P p_pair[]      = {REQ("p", PTS), REQ("q", PTS), OPT("distinct", W, "False")};
static const P p_fit[]       = {REQ("p", PTS), REQ("ref", PTS), OPT("on", W, "None"), OPT("weights", W, "None")};
static const P p_within[]    = {REQU("r", W, LEN), REQU("of", W, LEN)};
static const P p_reduce[]    = {REQU("a", W, RES), OPT("axis", W, "None"), OPT("by", W, "None")};
static const P p_two[]       = {REQU("a", W, RES), REQU("b", W, RES)};
static const P p_percentile[] = {REQ("a", W), REQ("q", W), OPT("axis", W, "None"), OPT("by", W, "None")};
static const P p_clip[]      = {REQU("x", W, RES), REQU("lo", W, RES), REQU("hi", W, RES)};
static const P p_atan2[]     = {REQ("y", W), {"x", W, true, VIAL_ARG_LIKE, "y", NULL}};
static const P p_uv[]        = {REQ("u", W), REQ("v", W)};
static const P p_norm[]      = {REQ("v", W), OPT("axis", W, "-1")};
static const P p_normalize[] = {REQ("v", W)};
static const P p_where[]     = {REQ("c", W), REQU("a", W, RES), REQU("b", W, RES)};
static const P p_a_axis0[]   = {REQ("a", W), OPT("axis", W, "0")};
static const P p_a_axis1[]   = {REQ("a", W), OPT("axis", W, "-1")};
static const P p_zip[]       = {REQ("a", W), REQ("b", W)};
static const P p_common[]    = {REQ("a", W), REQ("b", W), OPT("match", W, "'id'")};
static const P p_spread[]    = {REQ("values", W), REQ("groups", W), OPT("combine", W, "None")};
static const P p_missing_where[] = {REQ("c", W), REQ("x", W)};
static const P p_filled[]    = {REQU("x", W, RES), REQU("v", W, RES)};
static const P p_zeros[]     = {REQ("shape", W), OPT("unit", W, "None")};
static const P p_full[]      = {REQ("shape", W), REQ("value", W), OPT("unit", W, "None")};
static const P p_linspace[]  = {REQU("lo", W, RES), REQU("hi", W, RES), REQ("n", W)};
static const P p_arange[]    = {REQU("lo", W, RES), REQU("hi", W, RES), OPTU("step", W, RES, "1")};
static const P p_reshape[]   = {REQ("a", W), REQ("shape", W)};
static const P p_concatenate[] = {REQU("arrays", W, RES), OPT("axis", W, "0")};
static const P p_covariance[] = {REQ("x", W), OPT("axis", W, "0")};
static const P p_solve[]     = {REQ("m", W), REQ("b", W)};
static const P p_smiles[]    = {REQ("pattern", W), OPT("scope", W, "None"), OPT("level", W, "'molecule'"), OPT("mode", W, "'unique'")};
static const P p_bond[]      = {OPT("s", W, "None"), OPT("kind", W, "'covalent'"), OPT("order", W, "None"), OPT("origin", W, "None")};
static const P p_changes[]   = {OPT("s", W, "None"), OPT("tolerance", W, "0.1"), OPT("breakable", W, "['file', 'inferred']")};
static const P p_attr[]      = {REQ("path", W), OPT("of", W, "None")};
static const P p_histogram[] = {REQ("x", W), OPT("axis", W, "'frame'"), REQ("bins", W), {"range", W, true, VIAL_ARG_LIKE, "x", NULL},
                                OPT("density", W, "False")};
static const P p_rdf[]       = {REQU("a", W, LEN), REQU("b", W, LEN), REQU("cutoff", W, LEN), OPT("bins", W, "None")};
static const P p_sdf[]       = {REQ("structures", W), REQU("target", W, LEN), REQU("extent", W, LEN), OPT("samples", W, "4"),
                                OPTU("ref", W, LEN, "None"), OPT("weights", W, "None"), OPTU("sigma", W, LEN, "None")};
static const P p_density[]   = {REQU("points", W, LEN), OPT("samples", W, "4"), OPTU("box", W, LEN, "None"), OPT("weights", W, "None"),
                                OPTU("sigma", W, LEN, "None")};
static const P p_volume[]    = {REQ("cloud", W), OPT("samples", W, "None"), OPTU("sigma", W, LEN, "None")};
static const P p_mcs[]       = {REQ("structures", W), OPT("match", W, "'element'"), OPT("least", W, "0.5")};
static const P p_smooth[]    = {REQ("x", W), REQ("n", W)};
static const P p_autocorrelation[] = {REQ("x", W), REQ("max_lag", W)};
static const P p_fold[]      = {REQ("step", W), REQ("x", W), REQ("init", W), OPT("skip", W, "True"), OPT("axis", W, "'frame'")};
static const P p_at[]        = {REQ("x", W), OPT("frame", W, "None"), OPT("time", W, "None")};
static const P p_shown[]     = {REQ("x", W), REQ("d", W)};
static const P p_marker[]    = {REQ("p", PT)};
static const P p_line[]      = {REQ("a", PT), REQ("b", PT), OPT("text", W, "None")};
static const P p_arrow[]     = {REQ("a", PT), OPT("b", PT, "None"), OPT("direction", PT, "None"), OPTU("length", FL, LEN, "None")};
static const P p_sphere[]    = {REQ("c", PT), REQU("r", FL, LEN)};
static const P p_arc[]       = {REQ("c", PT), REQ("a", PT), REQ("b", PT), OPT("text", W, "None")};
static const P p_disk[]      = {REQ("c", PT), REQ("n", PT), REQU("r", FL, LEN)};
static const P p_text[]      = {REQ("p", PT), REQ("x", W)};
static const P p_highlight[] = {REQ("s", ST)};
static const P p_label[]     = {REQ("a", W), OPT("axis", W, "0")};

#undef W
#undef PT
#undef PTS
#undef ST
#undef FL
#undef LEN
#undef RES

#define S1(a)       {{a, (uint8_t)MD_COUNTOF(a)}}
#define S2(a, b)    {{a, (uint8_t)MD_COUNTOF(a)}, {b, (uint8_t)MD_COUNTOF(b)}}
#define NOSIG       {{NULL, 0}}

// name, flags, plot, components, forms, result, what it is, where the reference lists it
static const vial_builtin_t builtins[] = {
    // Selectors, usable bare for all their units. Their keywords are select.c's (vial_select_keywords).
    {"particle", SEL, 0, NULL, NOSIG, "set", "the particles that match: atoms, beads and virtual sites; given sets, their particles as one set", "Selectors"},
    {"atom",     SEL, 0, NULL, NOSIG, "set", "particle(kind='atom')", "Selectors"},
    {"bead",     SEL, 0, NULL, NOSIG, "set", "particle(kind='bead')", "Selectors"},
    {"residue",  SEL, 0, NULL, NOSIG, "set[n]", "one set per residue", "Selectors"},
    {"part",     SEL, 0, NULL, NOSIG, "set[n]", "one set per part: a piece of a molecule by its bonds", "Selectors"},
    {"polymer",  SEL, 0, NULL, NOSIG, "set[n]", "one set per polymer strand, whole over the breaks of its chain", "Selectors"},
    {"molecule", SEL, 0, NULL, NOSIG, "set[n]", "one set per molecule: what the bonds hold together, or a topology's molecule", "Selectors"},
    {"chain",    SEL, 0, NULL, NOSIG, "set[n]", "one set per author chain id; one set by one id", "Selectors"},
    {"tail",     SEL, 0, NULL, NOSIG, "set[n]", "one set per tail of a lipid", "Selectors"},
    {"head",     SEL, 0, NULL, NOSIG, "set[n]", "one set per head of a lipid", "Selectors"},
    {"ring",     SEL, 0, NULL, NOSIG, "set[n]", "one set per ring of the bonds, 3 to 7 atoms", "Selectors"},
    {"group",    SEL, 0, NULL, NOSIG, "set[n]", "one set per named group of the data or the user; one set by one name", "Selectors"},
    {"fragment", SEL, 0, NULL, NOSIG, "set[n]", "one set per chemical piece of a molecule, by its name", "Selectors"},
    // Predefined sets
    {"protein",    SET, 0, NULL, NOSIG, "set", "the particles of the peptide parts", "Predefined sets"},
    {"nucleic",    SET, 0, NULL, NOSIG, "set", "the particles of the nucleic acid parts", "Predefined sets"},
    {"water",      SET, 0, NULL, NOSIG, "set", "the particles of the waters", "Predefined sets"},
    {"ion",        SET, 0, NULL, NOSIG, "set", "the particles of the ions", "Predefined sets"},
    {"lipid",      SET, 0, NULL, NOSIG, "set", "the particles of the lipids", "Predefined sets"},
    {"backbone",   SET, 0, NULL, NOSIG, "set", "particle(role='backbone')", "Predefined sets"},
    {"sidechain",  SET, 0, NULL, NOSIG, "set", "the amino acids' share of particle(role='side')", "Predefined sets"},
    {"nucleobase", SET, 0, NULL, NOSIG, "set", "particle(role='base')", "Predefined sets"},
    {"nucleoside", SET, 0, NULL, NOSIG, "set", "the nucleotides' share of particle(role='side')", "Predefined sets"},
    {"system",     SET | F, 0, NULL, NOSIG, "set", "every particle, whatever the scope", "Predefined sets"},
    // Per-particle properties
    {"mass",    F, 0, NULL, S1(p_s), "float[n] u", "the mass of each particle of a set", "Particle properties"},
    {"charge",  F, 0, NULL, S1(p_s), "float[n] e", "the charge of each particle of a set", "Particle properties"},
    {"element", F, 0, NULL, S1(p_s), "str[n]", "the element of each particle of a set", "Particle properties"},
    {"name",    F, 0, NULL, S1(p_s), "str[n]", "the name of each particle of a set", "Particle properties"},
    {"bfactor", F, 0, NULL, S1(p_s), "float[n] Å²", "the file's B-factor of each particle of a set", "Particle properties"},
    {"kind",          F, 0, NULL, S1(p_s), "str[n]", "atom, bead or virtual, of each particle of a set", "Particle properties"},
    {"type",          F, 0, NULL, S1(p_s), "str[n]", "the force field's type of each particle of a set", "Particle properties"},
    {"hybridization", F, 0, NULL, S1(p_s), "str[n]", "sp, sp2 or sp3, of each particle of a set; '' where it has none", "Particle properties"},
    {"aromatic",      F, 0, NULL, S1(p_s), "bool[n]", "whether each particle of a set is in an aromatic ring", "Particle properties"},
    {"metallic",      F, 0, NULL, S1(p_s), "bool[n]", "whether each particle of a set is of a metallic phase", "Particle properties"},
    {"hydrogens",     F, 0, NULL, S1(p_s), "int[n]", "the hydrogens attached to each particle of a set, explicit and implicit", "Particle properties"},
    {"formal_charge", F, 0, NULL, S1(p_s), "int[n]", "the formal charge of each particle of a set", "Particle properties"},
    {"weight", F, 0, NULL, S1(p_weight), "float[n]", "one weight per point, as weights= means it everywhere: masses, ones for None, or the array given", "Particle properties"},
    // Geometry
    {"com", F | PR, 0, NULL, S1(p_com), "float[3] Å", "the centre of mass, periodic-aware; of geometry with weights=None; maps over an array of sets", "Geometry"},
    {"displacement", F, 0, NULL, S1(p_two_points), "float[3] Å", "b minus a, by the minimum image", "Geometry"},
    {"closest_pair",  F, 0, NULL, S1(p_pair), "(float Å, int, int)", "the shortest distance from a point of p to a point of q, and the two points' indices", "Geometry"},
    {"farthest_pair", F, 0, NULL, S1(p_pair), "(float Å, int, int)", "the longest distance from a point of p to a point of q, and the two points' indices", "Geometry"},
    {"angle",    F, 0, NULL, S2(p_angle, p_points1), "float °", "the angle at b; or of three points stacked along a last dimension, float[3][3] or set[3]", "Geometry"},
    {"dihedral", F, 0, NULL, S2(p_dihedral, p_points1), "float °", "the dihedral about b-c, in (-180, 180]; or of four points stacked along a last dimension", "Geometry"},
    {"pucker", F, 0, NULL, S1(p_r_set), "(float Å, float °, float °)", "a ring's Cremer-Pople amplitude Q, theta and phase", "Geometry"},
    {"backbone_angles", F, MD_VIAL_PLOT_HISTOGRAM, backbone_angles, S1(p_r_set), "float[3] °", "phi, psi and omega of the residue a set is in", "Geometry"},
    {"pseudorotation", F, 0, NULL, S1(p_r_set), "(float °, float °)", "a furanose's phase P and amplitude, after Altona and Sundaralingam", "Geometry"},
    {"contacts", F, MD_VIAL_PLOT_HEATMAP, NULL, S1(p_contacts), "bool[n][m]", "whether each set of a touches each set of b: surfaces within surface_distance, or centres within cutoff", "Geometry"},
    {"within", F, 0, NULL, S1(p_within), "set, frame", "the scope's particles within r of any particle or point of `of`, which is always written of=", "Geometry"},
    {"fit", F, 0, NULL, S1(p_fit), "float[n][3] Å", "p superposed onto ref, by the particles in on=", "Geometry"},
    // Reductions
    {"sum",    F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the sum over every dimension, over axis=, or in groups by=", "Reductions"},
    {"mean",   F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the mean; circular for a periodic value", "Reductions"},
    {"min",    F, 0, NULL, S2(p_reduce, p_two), "the dimensions not reduced", "the least value; of two arguments, the lesser of each pair", "Reductions"},
    {"max",    F, 0, NULL, S2(p_reduce, p_two), "the dimensions not reduced", "the greatest value; of two arguments, the greater of each pair", "Reductions"},
    {"std",    F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the standard deviation; circular for a periodic value", "Reductions"},
    {"var",    F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the variance, in the unit squared", "Reductions"},
    {"any",    F, 0, NULL, S1(p_reduce), "bool", "whether any is true; of an array of sets, their union", "Reductions"},
    {"all",    F, 0, NULL, S1(p_reduce), "bool", "whether all are true; of an array of sets, their intersection", "Reductions"},
    {"argmin", F, 0, NULL, S1(p_reduce), "int", "the position of the least value along the reduced dimension", "Reductions"},
    {"argmax", F, 0, NULL, S1(p_reduce), "int", "the position of the greatest value along the reduced dimension", "Reductions"},
    {"len",    F, 0, NULL, S1(p_a), "int", "the extent of an array's first dimension: how many sets, not how many particles", "Reductions"},
    {"count",  F, 0, NULL, S1(p_s), "int", "the number of particles in a set, or in each set of an array", "Reductions"},
    {"prod",   F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the product, of numbers without a unit", "Reductions"},
    {"median", F, 0, NULL, S1(p_reduce), "the dimensions not reduced", "the middle value", "Reductions"},
    {"percentile", F, 0, NULL, S1(p_percentile), "the dimensions not reduced", "the q-th percentile, q from 0 to 100, interpolated as NumPy's default", "Reductions"},
    // Math
    {"abs",   F, 0, NULL, S1(p_x), "as x", "the absolute value", "Math"},
    {"floor", F, 0, NULL, S1(p_x), "as x", "rounded down", "Math"},
    {"ceil",  F, 0, NULL, S1(p_x), "as x", "rounded up", "Math"},
    {"round", F, 0, NULL, S1(p_x), "as x", "rounded to the nearest whole number", "Math"},
    {"clip",  F, 0, NULL, S1(p_clip), "as x", "x kept within lo and hi", "Math"},
    {"sqrt",  F, 0, NULL, S1(p_x), "float", "the square root, with the unit's", "Math"},
    {"exp",   F, 0, NULL, S1(p_x), "float", "e to the power of x, a value without a unit", "Math"},
    {"log",   F, 0, NULL, S1(p_x), "float", "the natural logarithm of a value without a unit", "Math"},
    {"log10", F, 0, NULL, S1(p_x), "float", "the logarithm to base 10 of a value without a unit", "Math"},
    {"sin",   F, 0, NULL, S1(p_x), "float", "the sine of an angle; a number without a unit is in degrees", "Math"},
    {"cos",   F, 0, NULL, S1(p_x), "float", "the cosine of an angle; a number without a unit is in degrees", "Math"},
    {"tan",   F, 0, NULL, S1(p_x), "float", "the tangent of an angle; a number without a unit is in degrees", "Math"},
    {"asin",  F, 0, NULL, S1(p_x), "float °", "the angle whose sine is x", "Math"},
    {"acos",  F, 0, NULL, S1(p_x), "float °", "the angle whose cosine is x", "Math"},
    {"atan",  F, 0, NULL, S1(p_x), "float °", "the angle whose tangent is x", "Math"},
    {"atan2", F, 0, NULL, S1(p_atan2), "float °", "the angle of the point (x, y)", "Math"},
    {"dot",   F, 0, NULL, S1(p_uv), "float", "the sum of products over the last dimension, row by row: NumPy's vecdot", "Math"},
    {"cross", F, 0, NULL, S1(p_uv), "float[3]", "the cross product over a last dimension of 3, row by row", "Math"},
    {"norm",  F, 0, NULL, S1(p_norm), "float", "the length over a dimension", "Math"},
    {"normalize", F, 0, NULL, S1(p_normalize), "as v", "v divided by its length over the last dimension", "Math"},
    {"where", F, 0, NULL, S1(p_where), "as a and b", "a where c is true, b elsewhere", "Math"},
    {"unitless", F, 0, NULL, S1(p_x), "as x, without a unit", "x without its unit, on purpose: the number in VIAL's unit", "Math"},
    {"float", F | K, 0, NULL, S1(p_x), "float", "the same values as floats, keeping the unit", "Math"},
    {"int",   F | K, 0, NULL, S1(p_x), "int", "the same values as ints, truncated toward zero, keeping the unit", "Math"},
    // Arrays
    {"diff",    F, 0, NULL, S1(p_a_axis0), "one shorter along axis", "the differences of neighbours along a dimension", "Arrays"},
    {"cumsum",  F, 0, NULL, S1(p_a_axis0), "as a", "the running sum along a dimension", "Arrays"},
    {"sort",    F, 0, NULL, S1(p_a_axis1), "as a", "the values along a dimension in ascending order", "Arrays"},
    {"argsort", F, 0, NULL, S1(p_a_axis1), "int, as a", "the positions that would sort a along a dimension", "Arrays"},
    {"zip",     F, 0, NULL, S1(p_zip), "pairs", "Python's: pairs the elements of a and b in order, for a comprehension", "Arrays"},
    {"range",   F, 0, NULL, S1(p_n), "int[n]", "Python's: the positions 0 to n - 1", "Arrays"},
    {"common",  F, 0, NULL, S1(p_common), "(set[k], set[k])", "the elements of a and b that match, as two arrays in a's order", "Arrays"},
    {"label",   F, 0, NULL, S1(p_label), "str[n]", "the labels of a dimension", "Arrays"},
    {"spread",  F, 0, NULL, S1(p_spread), "one value per particle", "each particle of a group given that group's value, the reverse of by=", "Arrays"},
    {"missing_where", F, 0, NULL, S1(p_missing_where), "as x, | missing", "x with the entries where c is true marked missing", "Arrays"},
    {"valid",   F, 0, NULL, S1(p_x), "bool, as x", "true where x is present", "Arrays"},
    {"filled",  F, 0, NULL, S1(p_filled), "as x", "x with its missing entries replaced by v", "Arrays"},
    {"zeros",   F, 0, NULL, S1(p_zeros), "float, of shape", "zeros of a shape: an int, a tuple of ints or shape(a)", "Arrays"},
    {"ones",    F, 0, NULL, S1(p_zeros), "float, of shape", "ones of a shape", "Arrays"},
    {"full",    F, 0, NULL, S1(p_full), "float, of shape", "a value repeated over a shape", "Arrays"},
    {"zeros_like", F, 0, NULL, S1(p_x), "as x", "zeros of x's dtype, shape, unit and descriptions", "Arrays"},
    {"ones_like",  F, 0, NULL, S1(p_x), "as x", "ones of x's dtype, shape, unit and descriptions", "Arrays"},
    {"shape",    F, 0, NULL, S1(p_a), "int[k]", "a's extents, which remember what each dimension runs over", "Arrays"},
    {"linspace", F, 0, NULL, S1(p_linspace), "float[n]", "n values from lo to hi, both included", "Arrays"},
    {"arange",   F, 0, NULL, S1(p_arange), "float[n]", "the values from lo up to hi, a step apart", "Arrays"},
    {"eye",      F, 0, NULL, S1(p_n), "float[n][n]", "the n by n identity matrix", "Arrays"},
    {"reshape",  F, 0, NULL, S1(p_reshape), "of shape", "the same values in a new shape of as many elements; -1 infers one extent", "Arrays"},
    {"flatten",  F, 0, NULL, S1(p_a), "one dimension", "the values of a in one dimension", "Arrays"},
    {"concatenate", F, 0, NULL, S1(p_concatenate), "joined along axis", "the arrays of a tuple or a list joined along an existing dimension", "Arrays"},
    {"covariance", F, 0, NULL, S1(p_covariance), "float[n][n]", "the covariance of the n values of x over a dimension or the frames", "Linear algebra"},
    {"eigh",  F, 0, NULL, S1(p_m), "(float[n], float[n][n])", "the eigenvalues, ascending, and the eigenvectors in the columns, of a symmetric matrix", "Linear algebra"},
    {"trace", F, 0, NULL, S1(p_m), "float", "the sum of the diagonal of a square matrix", "Linear algebra"},
    {"det",   F, 0, NULL, S1(p_m), "float", "the determinant of a square matrix", "Linear algebra"},
    {"inv",   F, 0, NULL, S1(p_m), "float[n][n]", "the inverse of a square matrix", "Linear algebra"},
    {"solve", F, 0, NULL, S1(p_solve), "as b", "the x of m x = b, for a square matrix m", "Linear algebra"},
    // Sets, patterns, bonds, attributes
    {"smiles",       F, 0, NULL, S1(p_smiles), "set[k]", "one set per match of a SMILES pattern", "Patterns, bonds and attributes"},
    {"smiles_atoms", F, 0, NULL, S1(p_smiles), "set[k][w]", "one particle per pattern atom of each match, in pattern order", "Patterns, bonds and attributes"},
    {"bond",   F, 0, NULL, S1(p_bond), "set[n][2]", "per bond with both ends in s, its two particles; bare, every bond the system stores", "Patterns, bonds and attributes"},
    {"formed", F, 0, NULL, S1(p_changes), "set[?][2], frame", "the bonds of the frame that the system does not have, with an atom in s", "Patterns, bonds and attributes"},
    {"broken", F, 0, NULL, S1(p_changes), "set[?][2], frame", "the system's bonds that the frame has broken, with an atom in s", "Patterns, bonds and attributes"},
    {"attr",   F, 0, NULL, S1(p_attr), "as the attribute", "an attribute of the run by its path, or a per-particle one by its name with of=", "Patterns, bonds and attributes"},
    // Frames
    {"histogram", F, MD_VIAL_PLOT_BINS, NULL, S1(p_histogram), "float[bins], trajectory", "the counts of x in bins over range, over the frames", "Frames"},
    {"rdf",       F, MD_VIAL_PLOT_BINS, NULL, S1(p_rdf), "float[bins], trajectory", "the radial distribution function of b about a, from 0 to cutoff or over lo..hi", "Frames"},
    {"sdf",       F, 0, NULL, S1(p_sdf), "point_cloud[nx][ny][nz] count/Å³, trajectory", "target's points about the structures, each fitted every frame onto the reference", "Frames"},
    {"density",   F, 0, NULL, S1(p_density), "point_cloud[nx][ny][nz] count/Å³, trajectory", "the points in a box, or over the unit cell", "Frames"},
    {"volume",    F, 0, NULL, S1(p_volume), "float[nx][ny][nz] count/Å³, trajectory", "a point cloud's volume on a grid of samples per Å, smoothed by sigma; by default the cloud's own", "Frames"},
    {"mcs",       F, 0, NULL, S1(p_mcs), "set[k][w]", "which particles of each structure play the parts of which of the first: their largest common substructure", "Patterns, bonds and attributes"},
    {"smooth",    F, 0, NULL, S1(p_smooth), "as x, per frame", "the mean of x over a centred window of n frames, n odd; circular for a periodic value", "Frames"},
    {"derivative", F, 0, NULL, S1(p_x), "as x per ps, per frame", "the change of x over time, by central differences; the short way round for a periodic value", "Frames"},
    {"autocorrelation", F, 0, NULL, S1(p_autocorrelation), "float[max_lag + 1], trajectory", "the autocorrelation of x over the frames, 1 at lag 0", "Frames"},
    {"fold", F, 0, NULL, S1(p_fold), "as init, per frame; [n] and init's shape along axis=0", "one state stepped over the frames in order, or along the first dimension of x: step(state, value) gives the next state", "Frames"},
    {"at",   F, 0, NULL, S1(p_at), "as x, static", "x at frame k, or at the frame closest to a time, read once before the other frames", "Frames"},
    {"time",  F, 0, NULL, NOSIG, "float64 ps, frame", "the time of the frame", "Frames"},
    {"frame", F, 0, NULL, NOSIG, "int, frame", "the number of the frame, from 0", "Frames"},
    // Drawing
    {"shown",  F, 0, NULL, S1(p_shown), "as x", "x, with the drawing d shown when it is hovered", "Drawing"},
    {"marker", F, 0, NULL, S1(p_marker), "drawing", "a point, marked", "Drawing"},
    {"line",   F, 0, NULL, S1(p_line), "drawing", "a segment, labelled at its middle with text=", "Drawing"},
    {"arrow",  F, 0, NULL, S1(p_arrow), "drawing", "a segment with a head, from a to b, or from a along direction= for length=", "Drawing"},
    {"sphere", F, 0, NULL, S1(p_sphere), "drawing", "a sphere of radius r", "Drawing"},
    {"arc",    F, 0, NULL, S1(p_arc), "drawing", "the angle at c from a to b, labelled with text=", "Drawing"},
    {"disk",   F, 0, NULL, S1(p_disk), "drawing", "a disk of radius r through c with normal n: a plane", "Drawing"},
    {"text",   F, 0, NULL, S1(p_text), "drawing", "text at p: a number with its unit, or a string", "Drawing"},
    {"highlight", F, 0, NULL, S1(p_highlight), "drawing", "a set's particles, highlighted", "Drawing"},
    // Constants
    {"pi", VIAL_BUILTIN_VALUE, 0, NULL, NOSIG, "float", "3.1415927", "Math"},
    // Properties that exist only after a dot
    {"T",   PR, 0, NULL, NOSIG, "the dimensions reversed", "a.T: an array with its dimensions reversed", "Properties"},
    {"xyz", PR, 0, NULL, NOSIG, "float[n][3] Å", "s.xyz: a set's positions; coordinates themselves on coordinates", "Properties"},
    {"x",   PR, 0, NULL, NOSIG, "float[n] Å", "s.x: the first component of the positions", "Properties"},
    {"y",   PR, 0, NULL, NOSIG, "float[n] Å", "s.y: the second component of the positions", "Properties"},
    {"z",   PR, 0, NULL, NOSIG, "float[n] Å", "s.z: the third component of the positions", "Properties"},
    // Kinds, for annotations only
    {"set",    K, 0, NULL, NOSIG, NULL, "a parameter's kind: one set per call", "Kinds"},
    {"point",  K, 0, NULL, NOSIG, NULL, "a parameter's kind: one position, float[3], or a set of one particle", "Kinds"},
    {"points", K, 0, NULL, NOSIG, NULL, "a parameter's kind: positions, float[n][3], one set as its particles' positions, or one point", "Kinds"},
    {"bool",   K, 0, NULL, NOSIG, NULL, "a parameter's kind: one element", "Kinds"},
};

#undef F
#undef SEL
#undef SET
#undef PR
#undef K

const vx_param_t* vial_builtin_params(const char* name, uint32_t np) {
    const vial_builtin_t* b = vial_builtin_find(md_str_from_cstr(name));
    for (uint32_t i = 0; b && i < VIAL_BUILTIN_MAX_SIGS; ++i) {
        if (b->sigs[i].params && b->sigs[i].np == np) return b->sigs[i].params;
    }
    return NULL;
}

size_t vial_builtin_signature(const vial_builtin_t* b, uint32_t form, bool kinds, char* buf, size_t cap) {
    if (!b || !cap || form >= VIAL_BUILTIN_MAX_SIGS) return 0;
    const vial_sig_t* sg = &b->sigs[form];
    if (!sg->params && !(form == 0 && (b->flags & VIAL_BUILTIN_FUNC) && !(b->flags & VIAL_BUILTIN_SELECTOR))) return 0;
    static const char* kind_names[] = {NULL, "set", "point", "points", "float", "int", "bool"};
    size_t n = 0;
    #define PUT(...) do { const int w_ = snprintf(buf + n, cap - n, __VA_ARGS__); if (w_ < 0) return 0; n = MD_MIN(n + (size_t)w_, cap - 1); } while (0)
    PUT("%s(", b->name);
    for (uint32_t i = 0; i < sg->np; ++i) {
        const vx_param_t* p = &sg->params[i];
        PUT("%s%s", i ? ", " : "", p->name);
        if (kinds && p->kind < MD_COUNTOF(kind_names) && kind_names[p->kind]) PUT(": %s", kind_names[p->kind]);
        if (!p->required && p->def) PUT("=%s", p->def);
    }
    PUT(")");
    #undef PUT
    return n;
}

const vial_builtin_t* vial_builtin_find(md_str_t name) {
    for (size_t i = 0; i < MD_COUNTOF(builtins); ++i) {
        if (md_str_eq(name, md_str_from_cstr(builtins[i].name))) return &builtins[i];
    }
    return NULL;
}

size_t vial_builtin_count(void) { return MD_COUNTOF(builtins); }
const vial_builtin_t* vial_builtin_at(size_t i) { return i < MD_COUNTOF(builtins) ? &builtins[i] : NULL; }
uint32_t vial_builtin_index(const vial_builtin_t* b) { return (uint32_t)(b - builtins); }

// v1's names, with what to write in VIAL
static const struct { const char* v1; const char* message; const char* fix; } v1_names[] = {
    {"distance_min",  "`distance_min` is v1; write distance(a, b, between='closest')", "distance"},
    {"distance_max",  "`distance_max` is v1; write distance(a, b, between='farthest')", "distance"},
    {"distance_pair", "`distance_pair` is v1; every pair is distance(a.xyz[:, None], b.xyz)", "distance"},
    {"coord",         "`coord` is v1; write s.xyz", NULL},
    {"resname",       "`resname` is v1; it is a keyword, particle(resname=...)", "particle"},
    {"resid",         "`resid` is v1; it is a keyword, particle(resid=...)", "particle"},
};

bool vial_builtin_v1(md_str_t name, const char** message, const char** fix) {
    for (size_t i = 0; i < MD_COUNTOF(v1_names); ++i) {
        if (md_str_eq(name, md_str_from_cstr(v1_names[i].v1))) {
            if (message) *message = v1_names[i].message;
            if (fix) *fix = v1_names[i].fix;
            return true;
        }
    }
    return false;
}

// Words a script may reach for that VIAL spells differently
static const struct { const char* word; const char* name; } synonyms[] = {
    {"centre", "com"}, {"center", "com"}, {"center_of_mass", "com"}, {"centroid_of", "centroid"},
    {"rg", "gyration"}, {"radius_of_gyration", "gyration"}, {"union", "any"}, {"intersection", "all"},
    {"stack", "concatenate"},
    // Names are singular, whatever the shape of what they give: the type says that
    {"particles", "particle"}, {"atoms", "atom"}, {"beads", "bead"}, {"residues", "residue"}, {"parts", "part"},
    {"polymers", "polymer"}, {"molecules", "molecule"}, {"chains", "chain"}, {"tails", "tail"}, {"heads", "head"},
    {"rings", "ring"}, {"groups", "group"}, {"fragments", "fragment"}, {"bonds", "bond"}, {"labels", "label"},
};

const char* vial_builtin_synonym(md_str_t word) {
    for (size_t i = 0; i < MD_COUNTOF(synonyms); ++i) {
        if (md_str_eq(word, md_str_from_cstr(synonyms[i].word))) return synonyms[i].name;
    }
    return NULL;
}
