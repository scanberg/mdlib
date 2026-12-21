#include "utest.h"
#include <md_system.h>
#include <md_types.h>
#include <md_element.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>

UTEST(atomic, enum_constants) {
    // Test that enum constants are correct
    EXPECT_EQ(MD_Z_X, 0);   // Unknown
    EXPECT_EQ(MD_Z_H, 1);   // Hydrogen
    EXPECT_EQ(MD_Z_He, 2);  // Helium
    EXPECT_EQ(MD_Z_C, 6);   // Carbon
    EXPECT_EQ(MD_Z_N, 7);   // Nitrogen
    EXPECT_EQ(MD_Z_O, 8);   // Oxygen
    EXPECT_EQ(MD_Z_P, 15);  // Phosphorus
    EXPECT_EQ(MD_Z_S, 16);  // Sulfur
    EXPECT_EQ(MD_Z_Ca, 20); // Calcium
    EXPECT_EQ(MD_Z_Cl, 17); // Chlorine
    EXPECT_EQ(MD_Z_Br, 35); // Bromine
    EXPECT_EQ(MD_Z_Na, 11); // Sodium
    EXPECT_EQ(MD_Z_Fe, 26); // Iron
    EXPECT_EQ(MD_Z_Og, 118); // Oganesson
}

UTEST(atomic, vdw_radii_main_group) {
    // The van der Waals radii of the main group elements, as Mantina et al. (J. Phys. Chem. A 2009, 113, 5806) give
    // them, which the table cites. In, Sn and Sb were once shifted by an entry.
    static const struct { md_atomic_number_t z; float r; } ref[] = {
        {MD_Z_H, 1.10f},  {MD_Z_He, 1.40f}, {MD_Z_Li, 1.81f}, {MD_Z_Be, 1.53f}, {MD_Z_B, 1.92f},  {MD_Z_C, 1.70f},
        {MD_Z_N, 1.55f},  {MD_Z_O, 1.52f},  {MD_Z_F, 1.47f},  {MD_Z_Ne, 1.54f}, {MD_Z_Na, 2.27f}, {MD_Z_Mg, 1.73f},
        {MD_Z_Al, 1.84f}, {MD_Z_Si, 2.10f}, {MD_Z_P, 1.80f},  {MD_Z_S, 1.80f},  {MD_Z_Cl, 1.75f}, {MD_Z_Ar, 1.88f},
        {MD_Z_K, 2.75f},  {MD_Z_Ca, 2.31f}, {MD_Z_Ga, 1.87f}, {MD_Z_Ge, 2.11f}, {MD_Z_As, 1.85f}, {MD_Z_Se, 1.90f},
        {MD_Z_Br, 1.83f}, {MD_Z_Kr, 2.02f}, {MD_Z_Rb, 3.03f}, {MD_Z_Sr, 2.49f}, {MD_Z_In, 1.93f}, {MD_Z_Sn, 2.17f},
        {MD_Z_Sb, 2.06f}, {MD_Z_Te, 2.06f}, {MD_Z_I, 1.98f},  {MD_Z_Xe, 2.16f}, {MD_Z_Cs, 3.43f}, {MD_Z_Ba, 2.68f},
        {MD_Z_Tl, 1.96f}, {MD_Z_Pb, 2.02f}, {MD_Z_Bi, 2.07f}, {MD_Z_Po, 1.97f}, {MD_Z_At, 2.02f}, {MD_Z_Rn, 2.20f},
        {MD_Z_Fr, 3.48f}, {MD_Z_Ra, 2.83f},
    };
    for (size_t i = 0; i < sizeof(ref) / sizeof(ref[0]); ++i) {
        EXPECT_NEAR(ref[i].r, md_atomic_number_vdw_radius(ref[i].z), 1e-6f);
    }
}

UTEST(atomic, symbol_lookup) {
    // Test symbol lookup functions
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("H"), false), MD_Z_H);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("C"), false), MD_Z_C);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("He"), false), MD_Z_He);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("Ca"), false), MD_Z_Ca);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("Unknown"), false), MD_Z_X);
    
    // Test case insensitive lookup
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("h"), true), MD_Z_H);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("ca"), true), MD_Z_Ca);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("HE"), true), MD_Z_He);
}

UTEST(atomic, symbol_from_number) {
    // Test reverse lookup
    md_str_t h_symbol = md_atomic_number_symbol(MD_Z_H);
    EXPECT_TRUE(md_str_eq_cstr(h_symbol, "H"));
    
    md_str_t c_symbol = md_atomic_number_symbol(MD_Z_C);
    EXPECT_TRUE(md_str_eq_cstr(c_symbol, "C"));
    
    md_str_t ca_symbol = md_atomic_number_symbol(MD_Z_Ca);
    EXPECT_TRUE(md_str_eq_cstr(ca_symbol, "Ca"));
}

UTEST(atomic, element_properties) {
    // Test that we can get basic properties
    EXPECT_GT(md_atomic_number_vdw_radius(MD_Z_H), 0.0f);
    EXPECT_GT(md_atomic_number_covalent_radius(MD_Z_C), 0.0f);
    EXPECT_GT(md_atomic_number_max_valence(MD_Z_C), 0);
    EXPECT_GT(md_atomic_number_cpk_color(MD_Z_C), 0);
}

// The masses against the standard atomic weights (CIAAW; the longest lived isotope where an element has none), by atomic
// number, and back from the mass to the element
UTEST(atomic, masses) {
    static const float ref[] = {    // From hydrogen to fermium
        1.008, 4.0026, 6.94, 9.01218, 10.81, 12.011, 14.007, 15.999, 18.9984, 20.1797,
        22.9898, 24.305, 26.9815, 28.085, 30.9738, 32.06, 35.45, 39.95, 39.0983, 40.078,
        44.9559, 47.867, 50.9415, 51.9961, 54.938, 55.845, 58.9332, 58.6934, 63.546, 65.38,
        69.723, 72.63, 74.9216, 78.971, 79.904, 83.798, 85.4678, 87.62, 88.9058, 91.224,
        92.9064, 95.95, 98, 101.07, 102.905, 106.42, 107.868, 112.414, 114.818, 118.71,
        121.76, 127.6, 126.904, 131.293, 132.905, 137.327, 138.905, 140.116, 140.908, 144.242,
        145, 150.36, 151.964, 157.25, 158.925, 162.5, 164.93, 167.259, 168.934, 173.045,
        174.967, 178.486, 180.948, 183.84, 186.207, 190.23, 192.217, 195.084, 196.967, 200.592,
        204.38, 207.2, 208.98, 209, 210, 222, 223, 226, 227, 232.038,
        231.036, 238.029, 237, 244, 243, 247, 247, 251, 252, 257,
    };
    for (int z = 1; z <= (int)MD_COUNTOF(ref); ++z) {
        const float mass = md_atomic_number_mass((md_atomic_number_t)z);
        EXPECT_NEAR(ref[z - 1], mass, 0.04f);
        // Curium and berkelium are both 247
        const int expected = (z == MD_Z_Bk) ? MD_Z_Cm : z;
        EXPECT_EQ(expected, (int)md_atomic_number_infer_from_mass(mass));
    }
    EXPECT_EQ(MD_Z_U,  md_atomic_number_infer_from_mass(238.029f));
    EXPECT_EQ(MD_Z_Th, md_atomic_number_infer_from_mass(232.038f));
    EXPECT_EQ(MD_Z_X,  md_atomic_number_infer_from_mass(0.0f));
    EXPECT_EQ(MD_Z_X,  md_atomic_number_infer_from_mass(72.0f));     // A Martini bead
}

UTEST(atomic, inference_water) {
    // Test water atom inference
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("O"), MD_STR_LIT("HOH"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("OW"), MD_STR_LIT("HOH"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("OH2"), MD_STR_LIT("WAT"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("H"), MD_STR_LIT("HOH"), 0), MD_Z_H);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("H1"), MD_STR_LIT("TIP3"), 0), MD_Z_H);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("HW"), MD_STR_LIT("SPC"), 0), MD_Z_H);
}

UTEST(atomic, inference_amino_acid) {
    // Test amino acid atom inference
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("CA"), MD_STR_LIT("ALA"), 0), MD_Z_C);  // Alpha carbon, not calcium
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("N"), MD_STR_LIT("GLY"), 0), MD_Z_N);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("C"), MD_STR_LIT("SER"), 0), MD_Z_C);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("O"), MD_STR_LIT("TRP"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("OXT"), MD_STR_LIT("PHE"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("OG"), MD_STR_LIT("SER"), 0), MD_Z_O);  // Serine hydroxyl
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("SG"), MD_STR_LIT("CYS"), 0), MD_Z_S);  // Cysteine sulfur
}

UTEST(atomic, inference_nucleic_acid) {
    // Test nucleic acid atom inference
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("P"), MD_STR_LIT("DA"), 0), MD_Z_P);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("OP1"), MD_STR_LIT("DG"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("O2P"), MD_STR_LIT("A"), 0), MD_Z_O);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("P"), MD_STR_LIT("U"), 0), MD_Z_P);
}

UTEST(atomic, inference_ions) {
    // Test ion inference (residue name is element)
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("NA"), MD_STR_LIT("NA"), 0), MD_Z_Na);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT(""), MD_STR_LIT("K"), 0), MD_Z_K);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("MG"), MD_STR_LIT("MG"), 0), MD_Z_Mg);
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("CL"), MD_STR_LIT("CL"), 0), MD_Z_Cl);
}

UTEST(atomic, inference_fallbacks) {
    // Test fallback mechanisms
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("CL12"), MD_STR_LIT(""), 0), MD_Z_Cl);  // Two-letter heuristic
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("BR1"), MD_STR_LIT(""), 0), MD_Z_Br);   // Two-letter heuristic
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("H123"), MD_STR_LIT(""), 0), MD_Z_H);   // First letter fallback
    EXPECT_EQ(md_atomic_number_infer_from_label(MD_STR_LIT("C99"), MD_STR_LIT(""), 0), MD_Z_C);    // First letter fallback
}

UTEST(atomic, backward_compatibility) {
    // Test that old API still works through wrappers
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("H"), true), MD_Z_H);
    EXPECT_EQ(md_atomic_number_from_symbol(MD_STR_LIT("ca"), true), MD_Z_Ca);
    
    md_str_t symbol = md_atomic_number_symbol(MD_Z_C);
    EXPECT_TRUE(md_str_eq_cstr(symbol, "C"));
    
    md_str_t name = md_atomic_number_name(MD_Z_O);
    EXPECT_TRUE(md_str_eq_cstr(name, "Oxygen"));
    
    EXPECT_GT(md_atomic_number_mass(MD_Z_C), 0.0f);
    EXPECT_GT(md_atomic_number_vdw_radius(MD_Z_H), 0.0f);
    EXPECT_GT(md_atomic_number_covalent_radius(MD_Z_N), 0.0f);
    EXPECT_GT(md_atomic_number_max_valence(MD_Z_C), 0);
    EXPECT_GT(md_atomic_number_cpk_color(MD_Z_O), 0);
}