#include "utest.h"

#include <md_vlx_basis.h>
#include <md_qm.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_array.h>

#include <math.h>
#include <string.h>

// The basis sets of VeloxChem (md_vlx_basis.h)

// One of no program: the elements in no order, one that there is none of, a function of a single primitive whose coefficient is not
// 1, and h functions of one element
static const char* text =
    "@BASIS_SET MADE_UP  !MADE-UP\n"
    "\n"
    "@ATOMBASIS O\n"
    "S 2   1\n"
    "5.0e+00  2.0e-01\n"
    "1.0e+00  9.0e-01\n"
    "P 1\n"
    "7.0e-01  1.0e+00\n"
    "S 1   1\n"
    "3.0e-01  5.0e-01\n"
    "D 1   1\n"
    "8.0e-01  1.0e+00\n"
    "@END\n"
    "\n"
    "@ATOMBASIS XX\n"
    "S 1   1\n"
    "1.0e+00  1.0e+00\n"
    "@END\n"
    "@ATOMBASIS H\n"
    "S 1   1\n"
    "1.2e+00  1.0e+00\n"
    "P 1   1\n"
    "9.0e-01  1.0e+00\n"
    "@END\n"
    "@ATOMBASIS FE\n"
    "H 1   1\n"
    "9.0e-01  1.0e+00\n"
    "@END\n"
    "0123456789abcdef0123456789abcdef\n";

UTEST(vlx_basis, shells_of_a_molecule) {
    md_allocator_i* alloc = md_get_heap_allocator();
    const md_atomic_number_t z[3] = { 1, 8, 1 };
    md_gto_basis_t basis = {0};
    ASSERT_TRUE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(text), z, 3, alloc));

    // By angular momentum, then by atom, then as in the file
    const uint32_t l[8]    = { 0, 0, 0, 0, 1, 1, 1, 2 };
    const uint32_t atom[8] = { 0, 1, 1, 2, 0, 1, 2, 1 };
    const uint32_t prim[8] = { 1, 2, 1, 1, 1, 1, 1, 1 };
    const float    first[8] = { 1.2f, 5.0f, 0.3f, 1.2f, 0.9f, 0.7f, 0.9f, 0.8f };
    ASSERT_EQ(8u, basis.num_shells);
    ASSERT_EQ(9u, basis.num_primitives);
    uint32_t offset = 0;
    for (size_t i = 0; i < 8; ++i) {
        EXPECT_EQ(l[i],    basis.shells[i].l);
        EXPECT_EQ(atom[i], basis.shells[i].atom_idx);
        EXPECT_EQ(prim[i], basis.shells[i].num_primitives);
        EXPECT_EQ(offset,  basis.shells[i].primitive_offset);
        EXPECT_EQ(first[i], basis.alpha[offset]);
        offset += prim[i];
    }
    // An s function of one primitive: (2 a / pi)^(3/4), whatever the coefficient
    EXPECT_NEAR(pow(2.0 * 0.3 / 3.14159265358979, 0.75), basis.coeff[3], 1.0e-6);

    // The rows of VeloxChem: 4 s functions, 3 p functions three times over, a d function five times
    const int expected[4 + 9 + 5] = { 0, 1, 2, 3,  4, 7, 10,  5, 8, 11,  6, 9, 12,  13, 14, 15, 16, 17 };
    int row[18];
    ASSERT_EQ(18u, md_gto_basis_num_sph_ao(&basis));
    md_vlx_basis_ao_rows(row, &basis);
    for (size_t i = 0; i < 18; ++i) EXPECT_EQ(expected[i], row[i]);
    md_gto_basis_free(&basis, alloc);
}

// The functions as VeloxChem has them are normalized: C^T S C of each is 1
UTEST(vlx_basis, functions_are_normalized) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const char* names[] = { "DEF2-SVP", "CC-PVQZ", "6-31G_D,P_", "ANO-S-MB" };
    const md_atomic_number_t z[2] = { 6, 9 };
    for (size_t n = 0; n < MD_COUNTOF(names); ++n) {
        char path[1024];
        snprintf(path, sizeof(path), "%s/../ext/veloxchem/basis/%s", MD_UNITTEST_SOURCE_DIR, names[n]);
        md_gto_basis_t basis = {0};
        ASSERT_TRUE(md_vlx_basis_init_from_file(&basis, md_str_from_cstr(path), z, 2, arena));
        const md_double3_t xyz[2] = { {0, 0, 0}, {0, 0, 2.5} };
        const size_t num_sph = md_gto_basis_num_sph_ao(&basis), num_ao = md_gto_basis_num_ao(&basis);
        double* S = md_alloc(arena, num_ao * num_ao * sizeof(double));
        ASSERT_EQ(num_ao, md_qm_compute_overlap(S, &basis, xyz, 2));
        double* sph  = md_alloc(arena, num_sph * sizeof(double));
        double* cart = md_alloc(arena, num_ao * sizeof(double));
        double worst = 0.0;
        for (size_t f = 0; f < num_sph; ++f) {
            memset(sph, 0, num_sph * sizeof(double));
            sph[f] = 1.0;
            ASSERT_EQ(num_ao, md_gto_sph_to_cart_vector(cart, sph, &basis));
            double sum = 0.0;
            for (size_t i = 0; i < num_ao; ++i) for (size_t j = 0; j < num_ao; ++j) sum += cart[i] * S[i * num_ao + j] * cart[j];
            worst = MD_MAX(worst, fabs(sum - 1.0));
        }
        EXPECT_LT(worst, 1.0e-6);
    }
    md_arena_allocator_destroy(arena);
}

UTEST(vlx_basis, refuses_what_it_cannot) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_gto_basis_t basis = {0};
    const md_atomic_number_t oxygen[1] = { 8 }, carbon[2] = { 8, 6 }, iron[1] = { 26 }, nothing[1] = { 0 };
    EXPECT_FALSE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(text), carbon, 2, alloc));     // Not covered
    EXPECT_FALSE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(text), iron, 1, alloc));       // h functions
    EXPECT_FALSE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(text), nothing, 1, alloc));    // No element
    const char* bad[] = {
        "",
        "ATOM      1  N   ALA A   1      11.104   6.134  -6.504\n",                 // Another file
        "@BASIS_SET A\n@ATOMBASIS O\nS 2   1\n5.0  1.0\n@END\n",                    // Fewer primitives than it says
        "@BASIS_SET A\n@ATOMBASIS O\nS 2   1\n5.0  1.0\n",                          // It ends
        "@BASIS_SET A\n@ATOMBASIS O\nK 1   1\n5.0  1.0\n@END\n",                    // No such angular momentum
        "@BASIS_SET A\n@ATOMBASIS O\nS -1   1\n@END\n",
        "@BASIS_SET A\n@ATOMBASIS O\nS 1   2\n5.0  1.0  2.0\n@END\n",             // Two functions at once
        "@BASIS_SET A\n@ATOMBASIS O\nS 1   1\n5.0  one\n@END\n",
    };
    for (size_t i = 0; i < MD_COUNTOF(bad); ++i) {
        EXPECT_FALSE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(bad[i]), oxygen, 1, alloc));
        EXPECT_EQ(0u, basis.num_shells);
        EXPECT_TRUE(basis.shells == NULL);
    }
    EXPECT_FALSE(md_vlx_basis_init_from_file(&basis, MD_STR_LIT("there/is/no/such/file"), oxygen, 1, alloc));
    // The others are as they were
    EXPECT_TRUE(md_vlx_basis_init_from_str(&basis, md_str_from_cstr(text), oxygen, 1, alloc));
    EXPECT_EQ(4u, basis.num_shells);
    md_gto_basis_free(&basis, alloc);
}
