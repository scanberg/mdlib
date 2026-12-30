#include "utest.h"

#include <md_system.h>
#include <md_gro.h>
#include <md_pdb.h>
#include <core/md_arena_allocator.h>
#include <core/md_str_source.h>
#include <core/md_vec_math.h>

#include <string.h>

// ### READING ###

UTEST(str_source, strs) {
    const md_str_t strs[] = { MD_STR_INIT("CA"), MD_STR_INIT(""), MD_STR_INIT("a longer one"), MD_STR_INIT("N"), MD_STR_INIT("O") };
    const md_str_source_t src = md_str_source(strs, MD_COUNTOF(strs));
    EXPECT_EQ(5u, src.count);
    for (size_t i = 0; i < 5; ++i) {
        const md_str_t s = md_str_source_get(src, i);
        EXPECT_TRUE(s.ptr == strs[i].ptr && s.len == strs[i].len);
    }

    // Any run of them, and nothing beyond it is written
    for (size_t beg = 0; beg <= 5; ++beg) {
        for (size_t n = 0; beg + n <= 5; ++n) {
            md_str_t out[6];
            for (size_t i = 0; i < 6; ++i) out[i] = MD_STR_LIT("untouched");
            EXPECT_EQ(n, md_str_source_extract(out, src, beg, n));
            for (size_t i = 0; i < n; ++i) EXPECT_TRUE(out[i].ptr == strs[beg + i].ptr && out[i].len == strs[beg + i].len);
            for (size_t i = n; i < 6; ++i) EXPECT_TRUE(md_str_eq_cstr(out[i], "untouched"));
        }
    }
}

// What a source does not have is empty, and not what was in the buffer
UTEST(str_source, past_the_last) {
    const md_name8_t names[] = { MD_NAME8("N"), MD_NAME8("CA"), MD_NAME8("C") };
    const md_str_source_t src = md_name8_source(names, 3);
    md_str_t out[4];
    for (size_t i = 0; i < 4; ++i) out[i] = MD_STR_LIT("before");
    EXPECT_EQ(1u, md_str_source_extract(out, src, 2, 4));
    EXPECT_TRUE(md_str_eq_cstr(out[0], "C"));
    for (size_t i = 1; i < 4; ++i) EXPECT_TRUE(md_str_empty(out[i]));
    out[0] = MD_STR_LIT("before");
    EXPECT_EQ(0u, md_str_source_extract(out, src, SIZE_MAX, 1));
    EXPECT_TRUE(md_str_empty(out[0]));
    EXPECT_TRUE(md_str_empty(md_str_source_get(src, 3)));

    // Sources of nothing
    const md_str_source_t none[] = { {0}, md_str_source(NULL, 7), md_name8_source(NULL, 7), md_name8_source(names, 0) };
    for (size_t k = 0; k < MD_COUNTOF(none); ++k) {
        EXPECT_EQ(0u, none[k].count);
        EXPECT_TRUE(md_str_empty(md_str_source_get(none[k], 0)));
        EXPECT_EQ(0u, md_str_source_extract(out, none[k], 0, 4));
        EXPECT_EQ(0u, md_str_source_extract(NULL, none[k], 0, 0));
    }
}

// Names of every length, up to one which fills its 8 characters and has no zero after it. The strings are the names in
// their place and no copies
UTEST(str_source, name8) {
    md_name8_t names[9];
    for (size_t n = 0; n <= 8; ++n) names[n] = md_name8_make((md_str_t){"ABCDEFGH", n});
    const md_str_source_t src = md_name8_source(names, 9);
    md_str_t out[9];
    ASSERT_EQ(9u, md_str_source_extract(out, src, 0, 9));
    for (size_t n = 0; n <= 8; ++n) {
        EXPECT_TRUE(md_str_eq(out[n], (md_str_t){"ABCDEFGH", n}));
        EXPECT_TRUE(out[n].ptr == names[n].buf);
    }
}

// A source of one's own: names within records of a file
typedef struct record_t {
    int  serial;
    char name[4];   // Blanks after it
} record_t;

static void extract_records(md_str_t out[], const md_str_source_t* src, size_t beg, size_t count) {
    const record_t* rec = (const record_t*)src->data + beg;
    for (size_t i = 0; i < count; ++i) out[i] = md_str_trim((md_str_t){rec[i].name, sizeof(rec[i].name)});
}

UTEST(str_source, of_ones_own) {
    const record_t rec[] = { {1, {'N',' ',' ',' '}}, {2, {'C','A',' ',' '}}, {3, {'H','G','1','1'}} };
    const md_str_source_t src = { .extract = extract_records, .data = rec, .count = MD_COUNTOF(rec) };
    EXPECT_TRUE(md_str_eq_cstr(md_str_source_get(src, 0), "N"));
    EXPECT_TRUE(md_str_eq_cstr(md_str_source_get(src, 1), "CA"));
    EXPECT_TRUE(md_str_eq_cstr(md_str_source_get(src, 2), "HG11"));
    EXPECT_EQ(0u, src.stride);
}

// Packed text of any stride
UTEST(str_source, packed) {
    static const char text[] = "ABCDEFGHIJKLMNOPQRS";
    const size_t strides[] = { 1, 3, 4, 8, 11, 16 };
    for (size_t k = 0; k < MD_COUNTOF(strides); ++k) {
        const size_t stride = strides[k], count = stride + 1;
        char data[17 * 16 + 1];
        memset(data, '#', sizeof(data));    // Which is of no string
        memset(data, 0, count * stride);
        for (size_t i = 0; i < count; ++i) memcpy(data + i * stride, text, i);  // Of every length, up to all of the stride
        const md_str_source_t src = md_str_source_packed(data, count, stride);
        ASSERT_EQ(count, src.count);
        EXPECT_EQ(stride, src.stride);
        md_str_t out[17];
        ASSERT_EQ(count, md_str_source_extract(out, src, 0, count));
        for (size_t i = 0; i < count; ++i) {
            EXPECT_TRUE(md_str_eq(out[i], (md_str_t){text, i}));
            EXPECT_TRUE(out[i].ptr == data + i * stride);
        }
        ASSERT_EQ(count - 1, md_str_source_extract(out, src, 1, count - 1));
        EXPECT_TRUE(out[0].ptr == data + stride);
    }
}

// Only packed text can be read directly: every other source has no stride
UTEST(str_source, stride) {
    const md_name8_t names[] = { MD_NAME8("N"), MD_NAME8("CA") };
    const md_str_source_t src = md_name8_source(names, 2);
    ASSERT_EQ(sizeof(md_name8_t), src.stride);
    EXPECT_EQ(0, memcmp((const char*)src.data + 1 * src.stride, "CA\0\0\0\0\0\0", 8));

    const md_str_t strs[] = { MD_STR_INIT("N"), MD_STR_INIT("CA") };
    const md_atom_data_t atom = {0};
    EXPECT_EQ(0u, md_str_source(strs, 2).stride);
    EXPECT_EQ(0u, md_atom_name_source(&atom).stride);
}

// ### THE NAMES OF ATOMS ###

UTEST(str_source, atom_names) {
    md_name8_t type_names[] = { MD_NAME8("?"), MD_NAME8("CA"), MD_NAME8("OW") };
    // The last atom is of a type there is none of
    md_particle_type_idx_t type_idx[] = { 1, 2, 0, 2, 1, 7 };
    const md_atom_data_t atom = { .count = 6, .type_idx = type_idx, .type = { .count = 3, .name = type_names } };
    const char* expected[] = { "CA", "OW", "?", "OW", "CA", "" };
    const md_str_source_t src = md_atom_name_source(&atom);
    ASSERT_EQ(6u, src.count);
    md_str_t out[6];
    ASSERT_EQ(6u, md_str_source_extract(out, src, 0, 6));
    for (size_t i = 0; i < 6; ++i) {
        EXPECT_TRUE(md_str_eq_cstr(out[i], expected[i]));
        EXPECT_TRUE(md_str_eq(out[i], md_atom_name(&atom, i)));
        EXPECT_TRUE(md_str_eq(out[i], md_str_source_get(src, i)));
    }
    EXPECT_EQ(2u, md_str_source_extract(out, src, 3, 2));
    EXPECT_TRUE(md_str_eq_cstr(out[0], "OW") && md_str_eq_cstr(out[1], "CA"));
}

// ### PARTICLE TYPES ###

// The names in reverse, to be read from the back: nothing the typing could take for an array of strings or of names
typedef struct reversed_t {
    const md_name8_t* names;
    size_t count;
} reversed_t;

static void extract_reversed(md_str_t out[], const md_str_source_t* src, size_t beg, size_t count) {
    const reversed_t* r = (const reversed_t*)src->data;
    for (size_t i = 0; i < count; ++i) out[i] = md_name8_str(&r->names[r->count - 1 - (beg + i)]);
}

// The types of a structure's atoms are the same whatever their names are read from
static void check_types_of_sources(int* utest_result, const char* path) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(4));
    md_system_t sys = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    const md_str_t file = md_str_from_cstr(path);
    ASSERT_TRUE(md_str_ends_with(file, MD_STR_LIT(".gro")) ? md_gro_system_init_from_file(&sys, &state, file, NULL) : md_pdb_system_init_from_file(&sys, &state, file, NULL));

    const size_t n = sys.atom.count;
    const size_t num_types = sys.atom.type.count;
    ASSERT_GT(n, 0u);
    md_name8_t* names = md_alloc(alloc, n * sizeof(md_name8_t));
    md_name8_t* back  = md_alloc(alloc, n * sizeof(md_name8_t));
    md_str_t*   strs  = md_alloc(alloc, n * sizeof(md_str_t));
    md_particle_type_idx_t* expected = md_alloc(alloc, n * sizeof(md_particle_type_idx_t));
    for (size_t i = 0; i < n; ++i) {
        names[i] = md_name8_make(md_atom_name(&sys.atom, i));
        back[n - 1 - i] = names[i];
        strs[i] = md_name8_str(&names[i]);
        expected[i] = sys.atom.type_idx[i];
    }
    const size_t num_res = sys.residue.typed_kind ? sys.residue.count : 0;
    uint8_t* expected_kind = md_alloc(alloc, num_res + 1);
    if (num_res) memcpy(expected_kind, sys.residue.typed_kind, num_res);

    // The same names packed at another stride
    char* wide = md_alloc(alloc, n * 11);
    memset(wide, 0, n * 11);
    for (size_t i = 0; i < n; ++i) memcpy(wide + i * 11, names[i].buf, sizeof(names[i].buf));

    const reversed_t rev = { back, n };
    const md_str_source_t src[] = {
        md_name8_source(names, n),
        md_str_source(strs, n),
        md_str_source_packed(wide, n, 11),
        { .extract = extract_reversed, .data = &rev, .count = n },
    };
    for (size_t k = 0; k < MD_COUNTOF(src); ++k) {
        memset(sys.atom.type_idx, 0, n * sizeof(md_particle_type_idx_t));
        md_system_infer_particle_types(&sys, src[k], NULL);
        EXPECT_EQ(num_types, sys.atom.type.count);      // Each is found again, none is new
        EXPECT_EQ(0, memcmp(expected, sys.atom.type_idx, n * sizeof(md_particle_type_idx_t)));
        EXPECT_EQ(num_res > 0, sys.residue.typed_kind != NULL);
        if (num_res && sys.residue.typed_kind) EXPECT_EQ(0, memcmp(expected_kind, sys.residue.typed_kind, num_res));
    }

    // Not one name for each atom: refused, and nothing is touched
    memset(sys.atom.type_idx, 0, n * sizeof(md_particle_type_idx_t));
    md_system_infer_particle_types(&sys, md_name8_source(names, n - 1), NULL);
    md_system_infer_particle_types(&sys, (md_str_source_t){0}, NULL);
    for (size_t i = 0; i < n; ++i) ASSERT_EQ(0, (int)sys.atom.type_idx[i]);
    md_vm_arena_destroy(alloc);
}

UTEST(str_source, types_of_a_protein)   { check_types_of_sources(utest_result, MD_UNITTEST_DATA_DIR "/1k4r.pdb"); }
UTEST(str_source, types_of_nucleotides) { check_types_of_sources(utest_result, MD_UNITTEST_DATA_DIR "/nucl-dna.gro"); }
UTEST(str_source, types_of_a_membrane)  { check_types_of_sources(utest_result, MD_UNITTEST_DATA_DIR "/martini/martini3_membrane.gro"); }
UTEST(str_source, types_of_martini2)    { check_types_of_sources(utest_result, MD_UNITTEST_DATA_DIR "/martini/martini2_membrane_protein.gro"); }

// Residues of one name and size are typed as the first of them only where all their names are the same: here one far
// down differs, the last of them or the first past those which are read at a time
UTEST(str_source, types_of_residues_alike_but_for_one_name) {
    enum { RES_SIZE = 130, NUM_RES = 4 };
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    md_str_t names[RES_SIZE * NUM_RES];
    sys.atom.count = MD_COUNTOF(names);
    md_array_resize(sys.atom.type_idx, sys.atom.count, alloc);
    memset(sys.atom.type_idx, 0, sys.atom.count * sizeof(md_particle_type_idx_t));
    md_particle_type_find_or_add(&sys.atom.type, MD_STR_LIT("?"), 0, 0, 0, 0, 0, alloc);
    md_array_push(sys.residue.atom_offset, 0, alloc);
    for (uint32_t r = 0; r < NUM_RES; ++r) {
        for (size_t i = 0; i < RES_SIZE; ++i) names[r * RES_SIZE + i] = i % 2 ? MD_STR_LIT("C1") : MD_STR_LIT("H1");
        md_array_push(sys.residue.name, md_name8_make(MD_STR_LIT("LIG")), alloc);
        md_array_push(sys.residue.atom_offset, (r + 1) * RES_SIZE, alloc);
        sys.residue.count += 1;
    }
    const size_t last = RES_SIZE - 1;
    names[1 * RES_SIZE + last] = MD_STR_LIT("N1");
    names[3 * RES_SIZE + 64]   = MD_STR_LIT("O1");

    // Extracted, and read where they are
    md_name8_t packed[MD_COUNTOF(names)];
    for (size_t i = 0; i < MD_COUNTOF(names); ++i) packed[i] = md_name8_make(names[i]);
    const md_str_source_t src[] = { md_str_source(names, sys.atom.count), md_name8_source(packed, sys.atom.count) };
    for (size_t k = 0; k < MD_COUNTOF(src); ++k) {
        memset(sys.atom.type_idx, 0, sys.atom.count * sizeof(md_particle_type_idx_t));
        md_system_infer_particle_types(&sys, src[k], NULL);
        for (size_t i = 0; i < sys.atom.count; ++i) {
            EXPECT_TRUE(md_str_eq(names[i], md_atom_name(&sys.atom, i)));
        }
        EXPECT_EQ(7, (int)md_atom_atomic_number(&sys.atom, 1 * RES_SIZE + last));
        EXPECT_EQ(6, (int)md_atom_atomic_number(&sys.atom, 2 * RES_SIZE + last));
        EXPECT_EQ(8, (int)md_atom_atomic_number(&sys.atom, 3 * RES_SIZE + 64));
    }
    md_vm_arena_destroy(alloc);
}

// ### ASSEMBLIES ###

UTEST(str_source, ids_of_assemblies) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_system_t sys = { .alloc = alloc };
    sys.instance.count = 2;

    const md_instance_idx_t inst[] = { 0, 1 };
    const uint32_t oper[] = { 0, 1, 2 };
    const md_assembly_gen_t gen = { .assembly_id = MD_STR_LIT("1"), .inst = inst, .inst_count = 2, .oper = oper, .oper_count = 3 };
    const md_float4x4_t M[] = { md_float4x4_ident(), md_float4x4_ident(), md_float4x4_ident() };

    // The storage keeps 8 characters of an id
    const md_str_t ids[] = { MD_STR_INIT("P"), MD_STR_INIT("1x61"), MD_STR_INIT("(X0)(1-60)") };
    const char* kept[] = { "P", "1x61", "(X0)(1-6" };
    ASSERT_TRUE(md_system_assemblies_init(&sys, &gen, 1, M, md_str_source(ids, 3), 3));
    ASSERT_EQ(3u, sys.assembly.oper_count);
    for (size_t i = 0; i < 3; ++i) EXPECT_TRUE(md_str_eq_cstr(MD_NAME8_STR(sys.assembly.oper_id[i]), kept[i]));

    // Without ids they are numbered
    const char* numbers[] = { "1", "2", "3" };
    ASSERT_TRUE(md_system_assemblies_init(&sys, &gen, 1, M, (md_str_source_t){0}, 3));
    ASSERT_EQ(3u, sys.assembly.oper_count);
    for (size_t i = 0; i < 3; ++i) EXPECT_TRUE(md_str_eq_cstr(MD_NAME8_STR(sys.assembly.oper_id[i]), numbers[i]));

    // Assemblies are told apart by all of their ids, of which 8 characters are kept
    const uint32_t first[] = { 0 }, second[] = { 1 }, third[] = { 2 };
    const md_assembly_gen_t rows[] = {
        { .assembly_id = MD_STR_LIT("assembly_1"), .inst = inst + 0, .inst_count = 1, .oper = first,  .oper_count = 1 },
        { .assembly_id = MD_STR_LIT("assembly_2"), .inst = inst + 1, .inst_count = 1, .oper = second, .oper_count = 1 },
        { .assembly_id = MD_STR_LIT("assembly_1"), .inst = inst + 1, .inst_count = 1, .oper = third,  .oper_count = 1 },
    };
    ASSERT_TRUE(md_system_assemblies_init(&sys, rows, 3, M, (md_str_source_t){0}, 3));
    ASSERT_EQ(2u, sys.assembly.count);
    EXPECT_TRUE(md_str_eq_cstr(md_assembly_id(&sys.assembly, 0), "assembly"));
    EXPECT_TRUE(md_str_eq_cstr(md_assembly_id(&sys.assembly, 1), "assembly"));
    EXPECT_EQ(2u, md_assembly_copy_count(&sys.assembly, 0));
    EXPECT_EQ(1u, md_assembly_copy_count(&sys.assembly, 1));

    // Not one for each operator: bad input, which leaves no assemblies
    EXPECT_FALSE(md_system_assemblies_init(&sys, &gen, 1, M, md_str_source(ids, 2), 3));
    EXPECT_EQ(0u, sys.assembly.oper_count);
    EXPECT_EQ(0u, sys.assembly.count);
    md_vm_arena_destroy(alloc);
}
