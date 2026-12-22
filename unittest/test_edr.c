#include "utest.h"
#include <md_io.h>
#include <math.h>

#include <md_edr.h>
#include <core/md_allocator.h>

#define MAX_VALIDATION_SAMPLES 100

static const md_edr_energy_t* edr_term(const md_edr_energies_t* e, const char* name) {
    for (size_t i = 0; i < e->num_energies; ++i) {
        if (md_str_eq_cstr(e->energy[i].name, name)) return &e->energy[i];
    }
    return NULL;
}

// What the files hold, and the terms in their units: what is written as a total is the sum of its two terms in every frame,
// which it is only if the names go with the values and the frames with each other
UTEST(edr, terms) {
    static const struct { const char* path; size_t num_frames, num_terms; double last_time, digits; const char* first; } files[] = {
        {MD_UNITTEST_DATA_DIR "/inside-md-pullout.edr", 3001, 104, 3000.0, 1.0e-6,  "G96Angle"},
        {MD_UNITTEST_DATA_DIR "/orires.edr",               2,  39,    0.02, 1.0e-6,  "Bond"},
        {MD_UNITTEST_DATA_DIR "/ener.edr",                51,  40,   10.0, 1.0e-6,  "LJ (SR)"},
        {MD_UNITTEST_DATA_DIR "/dhdl.edr",               101,  37,    1.0, 1.0e-12, "Angle"},     // In double precision
    };
    static const char* units[][2] = {{"Potential", "kJ/mol"}, {"Kinetic En.", "kJ/mol"}, {"Total Energy", "kJ/mol"}, {"Temperature", "K"}, {"Pressure", "bar"}};

    for (size_t f = 0; f < MD_COUNTOF(files); ++f) {
        md_edr_energies_t e = {0};
        ASSERT_TRUE(md_edr_energies_parse_file(&e, md_str_from_cstr(files[f].path), md_get_heap_allocator()));
        ASSERT_EQ(files[f].num_frames, e.num_frames);
        ASSERT_EQ(files[f].num_terms, e.num_energies);
        EXPECT_NEAR(0.0, e.frame_time[0], 1.0e-9);
        EXPECT_NEAR(files[f].last_time, e.frame_time[e.num_frames - 1], 1.0e-6);
        EXPECT_TRUE(md_str_eq_cstr(e.energy[0].name, files[f].first));

        for (size_t u = 0; u < MD_COUNTOF(units); ++u) {
            const md_edr_energy_t* term = edr_term(&e, units[u][0]);
            ASSERT_TRUE(term != NULL);
            char buf[32];
            md_unit_print(buf, sizeof(buf), term->unit);
            EXPECT_STREQ(units[u][1], buf);
        }

        const double* pot = edr_term(&e, "Potential")->values;
        const double* kin = edr_term(&e, "Kinetic En.")->values;
        const double* tot = edr_term(&e, "Total Energy")->values;
        double max_error = 0.0;
        for (size_t i = 0; i < e.num_frames; ++i) {
            max_error = MD_MAX(max_error, fabs(pot[i] + kin[i] - tot[i]) / MD_MAX(fabs(pot[i]), fabs(kin[i])));
        }
        EXPECT_LT(max_error, files[f].digits);
        md_edr_energies_free(&e);
    }
}

UTEST(edr, comprehensive_validation) {
    md_allocator_i* alloc = md_get_heap_allocator();
    
    // Test all available EDR files systematically
    md_str_t edr_files[] = {
        MD_STR_INIT(MD_UNITTEST_DATA_DIR "/ener.edr"),
        MD_STR_INIT(MD_UNITTEST_DATA_DIR "/dhdl.edr"),
        MD_STR_INIT(MD_UNITTEST_DATA_DIR "/inside-md-pullout.edr"),
        MD_STR_INIT(MD_UNITTEST_DATA_DIR "/orires.edr")
    };
    
    for (int f = 0; f < 4; ++f) {
        md_edr_energies_t energies = {0};
        bool result = md_edr_energies_parse_file(&energies, edr_files[f], alloc);
        ASSERT_TRUE(result);
        
        EXPECT_GT(energies.num_energies, 0);
        EXPECT_GT(energies.num_frames, 0);
        
        // Validate that frame times are reasonable
        for (int64_t i = 0; i < MD_MIN(MAX_VALIDATION_SAMPLES, energies.num_frames); ++i) {
            EXPECT_FALSE(isnan(energies.frame_time[i]));
            EXPECT_FALSE(isinf(energies.frame_time[i]));
            EXPECT_GE(energies.frame_time[i], 0.0);
        }
        
        // Validate that energy data is accessible
        for (int64_t j = 0; j < energies.num_energies; ++j) {
            if (energies.energy[j].values) {
                for (int64_t i = 0; i < MD_MIN(10, energies.num_frames); ++i) {
                    EXPECT_FALSE(isnan(energies.energy[j].values[i]));
                    EXPECT_FALSE(isinf(energies.energy[j].values[i]));
                }
            }
        }
        
        md_edr_energies_free(&energies);
    }
}

UTEST(edr, nonexistent_file) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_str_t path = MD_STR_INIT(MD_UNITTEST_DATA_DIR "/nonexistent.edr");
    
    md_edr_energies_t energies = {0};
    bool result = md_edr_energies_parse_file(&energies, path, alloc);
    EXPECT_FALSE(result);
    
    md_edr_energies_free(&energies);
}

// ### ATTRIBUTES ###

#include <md_system.h>

static const md_attribute_t* edr_attr(const md_system_t* sys, const char* path) {
    return md_attributes_find(&sys->attributes, md_str_from_cstr(path));
}

// Every term lands under <run>/edr along the file's own axis, tensors and vectors as one value, and
// the numbers are the file's own - in double, as the file may hold them.
UTEST(edr, supplement_publishes_terms_along_their_own_axis) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_edr_energies_t e = {0};
    ASSERT_TRUE(md_edr_energies_parse_file(&e, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/ener.edr"), alloc));

    md_system_t sys = {.alloc = alloc};
    ASSERT_TRUE(md_edr_system_supplement(&sys, &e, MD_STR_LIT("run/test")));

    const md_attribute_t* axis = edr_attr(&sys, "run/test/edr/time");
    ASSERT_TRUE(axis != NULL);
    EXPECT_EQ((uint32_t)e.num_frames, axis->format.shape[0]);
    EXPECT_TRUE(md_unit_equal(axis->unit, md_unit_picosecond()));

    // 40 terms: Vir-* and Pres-* fold into two tensors, Box-X/Y/Z and Box-Vel-XX/YY/ZZ into two
    // vectors, which leaves 20 attributes beside the axis.
    EXPECT_EQ(md_attributes_query(NULL, 0, &sys.attributes, MD_STR_LIT("run/test/edr")), 21u);

    const md_attribute_t* pot = edr_attr(&sys, "run/test/edr/potential");
    ASSERT_TRUE(pot != NULL);
    EXPECT_EQ(axis, md_attributes_axis(&sys.attributes, pot));
    EXPECT_TRUE(md_str_eq_cstr(pot->label, "Potential"));
    EXPECT_TRUE(md_unit_equal(pot->unit, edr_term(&e, "Potential")->unit));
    double v[9];
    md_attribute_slice_t row = md_attribute_slice_1(7);
    ASSERT_EQ(md_attribute_extract_f64(v, 9, &sys.attributes, pot, row, md_unit_none()), 1u);
    EXPECT_EQ(v[0], edr_term(&e, "Potential")->values[7]);

    // Folded names: the label keeps what GROMACS called it.
    const md_attribute_t* lj = edr_attr(&sys, "run/test/edr/lj_sr");
    ASSERT_TRUE(lj != NULL);
    EXPECT_TRUE(md_str_eq_cstr(lj->label, "LJ (SR)"));
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/kinetic_en") != NULL);
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/surf_surften") != NULL);

    // The virial is one 3x3 value per frame, row major: [0][1] is Vir-XY.
    const md_attribute_t* vir = edr_attr(&sys, "run/test/edr/vir");
    ASSERT_TRUE(vir != NULL);
    EXPECT_EQ(3u, vir->format.rank);
    EXPECT_EQ(3u, vir->format.shape[1]);
    EXPECT_EQ(3u, vir->format.shape[2]);
    EXPECT_EQ(1u, vir->format.components);
    ASSERT_EQ(md_attribute_extract_f64(v, 9, &sys.attributes, vir, row, md_unit_none()), 9u);
    EXPECT_EQ(v[1], edr_term(&e, "Vir-XY")->values[7]);
    EXPECT_EQ(v[5], edr_term(&e, "Vir-YZ")->values[7]);
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/vir_xx") == NULL);

    // Box-X/Y/Z is one 3-vector, and so is the diagonal Box-Vel-XX/YY/ZZ.
    const md_attribute_t* box = edr_attr(&sys, "run/test/edr/box");
    ASSERT_TRUE(box != NULL);
    EXPECT_EQ(1u, box->format.rank);
    EXPECT_EQ(3u, box->format.components);
    ASSERT_EQ(md_attribute_extract_f64(v, 9, &sys.attributes, box, row, md_unit_none()), 3u);
    EXPECT_EQ(v[2], edr_term(&e, "Box-Z")->values[7]);
    const md_attribute_t* box_vel = edr_attr(&sys, "run/test/edr/box_vel");
    ASSERT_TRUE(box_vel != NULL);
    EXPECT_EQ(3u, box_vel->format.components);

    md_attributes_free(&sys.attributes);
    md_edr_energies_free(&e);
}

static md_attribute_id_t edr_publish_run_axis(md_system_t* sys, const double* times, uint32_t n) {
    return md_attributes_create(&sys->attributes, &(md_attribute_desc_t){
        .path = MD_STR_INIT("run/test/time"),
        .format = {.type = MD_ATTRIBUTE_TYPE_F64, .components = 1, .rank = 1, .shape = {n}},
        .flags = MD_ATTRIBUTE_FLAG_TEMPORAL, .unit = md_unit_picosecond(),
        .data = times, .byte_size = n * sizeof(double)});
}

// A run that already has frames only takes an energy file that covers every one of them, and a
// refusal leaves the table as it was.
UTEST(edr, supplement_requires_every_frame_of_the_run) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_edr_energies_t e = {0};
    ASSERT_TRUE(md_edr_energies_parse_file(&e, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/ener.edr"), alloc));

    // ener.edr is written every 0.2 ps from 0 to 10 ps.
    {
        md_system_t sys = {.alloc = alloc};
        sys.attributes.alloc = alloc;
        const double frames[3] = {0.0, 1.0, 2.0};
        ASSERT_NE(edr_publish_run_axis(&sys, frames, 3), MD_ATTRIBUTE_INVALID);
        EXPECT_TRUE(md_edr_system_supplement(&sys, &e, MD_STR_LIT("run/test")));

        // Frame 2 of the run is 2 ps, which is row 10 of the file.
        size_t idx = 0;
        EXPECT_TRUE(md_attribute_axis_map(&idx, &sys.attributes, edr_attr(&sys, "run/test/time"), 2, &sys.attributes, edr_attr(&sys, "run/test/edr/time")));
        EXPECT_EQ(idx, 10u);
        md_attributes_free(&sys.attributes);
    }
    {
        md_system_t sys = {.alloc = alloc};
        sys.attributes.alloc = alloc;
        const double frames[2] = {0.0, 1.1};
        ASSERT_NE(edr_publish_run_axis(&sys, frames, 2), MD_ATTRIBUTE_INVALID);
        EXPECT_FALSE(md_edr_system_supplement(&sys, &e, MD_STR_LIT("run/test")));
        EXPECT_EQ(md_attributes_query(NULL, 0, &sys.attributes, MD_STR_LIT("run/test/edr")), 0u);
        md_attributes_free(&sys.attributes);
    }

    md_edr_energies_free(&e);
}

// A second energy file replaces the first rather than mixing its terms into an axis that only
// describes one of them.
UTEST(edr, supplement_replaces_the_previous_file) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = {.alloc = alloc};

    ASSERT_TRUE(md_edr_system_supplement_from_file(&sys, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/ener.edr"), &(md_load_desc_t){ .run = MD_STR_LIT("run/test") }));
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/box") != NULL);

    const md_attribute_t* src = edr_attr(&sys, "run/test/edr/source");
    ASSERT_TRUE(src != NULL);
    EXPECT_TRUE(md_str_eq_cstr(md_attribute_str(&sys.attributes, src, 0), MD_UNITTEST_DATA_DIR "/ener.edr"));

    ASSERT_TRUE(md_edr_system_supplement_from_file(&sys, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/dhdl.edr"), &(md_load_desc_t){ .run = MD_STR_LIT("run/test") }));
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/box") == NULL);
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/dvcoul_dl") != NULL);
    EXPECT_EQ(101u, edr_attr(&sys, "run/test/edr/time")->format.shape[0]);
    src = edr_attr(&sys, "run/test/edr/source");
    ASSERT_TRUE(src != NULL);
    EXPECT_TRUE(md_str_eq_cstr(md_attribute_str(&sys.attributes, src, 0), MD_UNITTEST_DATA_DIR "/dhdl.edr"));

    md_attributes_free(&sys.attributes);
}

// Times that go backwards cannot be searched, and a restarted run written with overlap is the usual
// way to get them.
UTEST(edr, supplement_refuses_decreasing_times) {
    md_allocator_i* alloc = md_get_heap_allocator();
    double times[3]  = {0.0, 2.0, 1.0};
    double values[3] = {1.0, 2.0, 3.0};
    md_edr_energy_t term = {.name = MD_STR_INIT("Potential"), .unit_str = MD_STR_INIT("kJ/mol"), .values = values};
    md_edr_energies_t e = {.num_frames = 3, .frame_time = times, .num_energies = 1, .energy = &term};

    md_system_t sys = {.alloc = alloc};
    EXPECT_FALSE(md_edr_system_supplement(&sys, &e, MD_STR_LIT("run/test")));
    times[2] = 4.0;
    EXPECT_TRUE(md_edr_system_supplement(&sys, &e, MD_STR_LIT("run/test")));
    EXPECT_TRUE(edr_attr(&sys, "run/test/edr/potential") != NULL);

    md_attributes_free(&sys.attributes);
}

// The pairs of energy groups of inside-md-pullout.edr, CA Protein AIN SOL rest, against a system which has those
// groups in that order, as its tpr would give them
UTEST(edr, term_groups) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    const char* names[] = { "CA", "Protein", "AIN", "SOL", "rest" };
    uint32_t idx[5];
    for (uint32_t i = 0; i < 5; ++i) {
        idx[i] = (uint32_t)md_system_group_add(&sys, md_str_from_cstr(names[i]), md_bitset_range(20 * i, 20 * i + 20), MD_GROUP_ORIGIN_GIVEN);
    }
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, idx, 5);

    md_edr_energies_t energies = {0};
    ASSERT_TRUE(md_edr_energies_parse_file(&energies, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/inside-md-pullout.edr"), alloc));
    size_t num_pairs = 0;
    for (size_t i = 0; i < energies.num_energies; ++i) {
        const md_str_t name = energies.energy[i].name;
        md_edr_term_groups_t tg;
        size_t colon;
        if ((colon = md_str_find_char(name, ':')) == MD_STR_NPOS) {
            EXPECT_FALSE(md_edr_term_groups(&tg, &sys, name));
            continue;
        }
        ++num_pairs;
        ASSERT_TRUE(md_edr_term_groups(&tg, &sys, name));
        EXPECT_EQ((uint32_t)MD_GROUP_ROLE_ENERGY, tg.role);
        EXPECT_EQ(2u, tg.count);
        EXPECT_LE(tg.group[0], tg.group[1]);    // In the order of energygrps
        // The names put back together are the term
        char buf[256];
        const md_str_t a = sys.group.name[tg.group[0]], b = sys.group.name[tg.group[1]];
        const int n = snprintf(buf, sizeof(buf), MD_STR_FMT "-" MD_STR_FMT, MD_STR_ARG(a), MD_STR_ARG(b));
        EXPECT_TRUE(md_str_eq(md_str_substr(name, colon + 1, SIZE_MAX), (md_str_t){buf, (size_t)n}));
    }
    // Coul-SR, LJ-SR, Coul-14 and LJ-14 of the 15 pairs of 5 groups
    EXPECT_EQ(4u * 15u, num_pairs);
    md_edr_energies_free(&energies);

    md_edr_term_groups_t tg;
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("LJ-SR:SOL-SOL")));
    EXPECT_EQ(idx[3], tg.group[0]);
    EXPECT_EQ(idx[3], tg.group[1]);
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:SOL-NA")));
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:SOL")));
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("T-NA")));
    md_system_free(&sys);
}

// Names with '-' in them, which only the groups tell apart
UTEST(edr, term_groups_dashes) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    const uint32_t protein_h = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("Protein-H"), md_bitset_range(0, 10), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t sol       = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("SOL"),       md_bitset_range(10, 50), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t non_water = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("non-Water"), md_bitset_range(50, 60), MD_GROUP_ORIGIN_GIVEN);
    // Decoys an index file could hold beside them: 'Protein' and 'H-SOL'
    const uint32_t protein   = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("Protein"),   md_bitset_range(0, 12), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t h_sol     = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("H-SOL"),     md_bitset_range(5, 50), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t tc_rest   = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("rest"),      md_bitset_range(10, 100), MD_GROUP_ORIGIN_GIVEN);

    md_edr_term_groups_t tg;
    // Without roles (an index file only): the first split of two groups, which here is the decoy pair
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-H-SOL")));
    EXPECT_EQ(protein, tg.group[0]);
    EXPECT_EQ(h_sol, tg.group[1]);

    // With the energy groups of a tpr: the pair in their order
    const uint32_t ener[] = { protein_h, sol, non_water };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, ener, 3);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-H-SOL")));
    EXPECT_EQ(protein_h, tg.group[0]);
    EXPECT_EQ(sol, tg.group[1]);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("LJ-14:non-Water-non-Water")));
    EXPECT_EQ(non_water, tg.group[0]);
    EXPECT_EQ(non_water, tg.group[1]);

    // T-coupling groups
    const uint32_t tc[] = { protein, tc_rest };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_TC, tc, 2);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("T-Protein")));
    EXPECT_EQ((uint32_t)MD_GROUP_ROLE_TC, tg.role);
    EXPECT_EQ(1u, tg.count);
    EXPECT_EQ(protein, tg.group[0]);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Lamb-rest")));
    EXPECT_EQ(tc_rest, tg.group[0]);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("T-non-Water")));   // By name, not a T-coupling group
    EXPECT_EQ(non_water, tg.group[0]);
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Temperature")));
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Pres-DC")));
    md_system_free(&sys);
}

// An index file gives the groups of inside-md-pullout's run, CA Protein AIN SOL, not covering the system; the energy file
// says they were the energy groups, in that order, with 'rest' the atoms of none of them
UTEST(edr, infer_group_roles) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    // In another order than energygrps, and one more the run did not use
    md_system_group_add(&sys, MD_STR_LIT("SOL"),     md_bitset_range(40, 80), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("Other"),   md_bitset_range(0, 100), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("CA"),      md_bitset_range(0, 5), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(5, 30), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("AIN"),     md_bitset_range(30, 40), MD_GROUP_ORIGIN_GIVEN);

    md_edr_energies_t energies = {0};
    ASSERT_TRUE(md_edr_energies_parse_file(&energies, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/inside-md-pullout.edr"), alloc));
    md_str_t* names = (md_str_t*)md_alloc(alloc, energies.num_energies * sizeof(md_str_t));
    for (size_t i = 0; i < energies.num_energies; ++i) names[i] = energies.energy[i].name;
    // The energy groups, and from T-System the T-coupling group: GROMACS' System, every atom, which the system had no group of
    EXPECT_EQ(2u, md_edr_system_infer_group_roles(&sys, names, energies.num_energies));
    size_t tr_n;
    const uint32_t* tr = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &tr_n);
    ASSERT_EQ(1u, tr_n);
    EXPECT_TRUE(md_str_eq(MD_STR_LIT("System"), sys.group.name[tr[0]]));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(0, 100), sys.group.atoms[tr[0]]));

    size_t r_n;
    const uint32_t* r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    ASSERT_EQ(5u, r_n);
    const char* order[] = { "CA", "Protein", "AIN", "SOL", "rest" };
    for (uint32_t i = 0; i < 5; ++i) EXPECT_TRUE(md_str_eq(md_str_from_cstr(order[i]), sys.group.name[r[i]]));
    const uint32_t rest = r[4];
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(80, 100), sys.group.atoms[rest]));

    // Every term of groups resolves, 'rest' too
    md_edr_term_groups_t tg;
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:SOL-rest")));
    EXPECT_EQ(r[3], tg.group[0]);
    EXPECT_EQ(rest, tg.group[1]);
    // Once set, it is left as it is
    EXPECT_EQ(0u, md_edr_system_infer_group_roles(&sys, names, energies.num_energies));
    EXPECT_EQ(7u, sys.group.count);

    md_free(alloc, names, energies.num_energies * sizeof(md_str_t));
    md_edr_energies_free(&energies);
    md_system_free(&sys);
}

UTEST(edr, infer_group_roles_refuses) {
    md_allocator_i* alloc = md_get_heap_allocator();
    const md_str_t terms[] = { MD_STR_LIT("Coul-SR:A-A"), MD_STR_LIT("Coul-SR:A-rest"), MD_STR_LIT("Coul-SR:rest-rest"), MD_STR_LIT("Potential") };

    // A group of the energy file the system does not have
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 10;
    md_system_group_add(&sys, MD_STR_LIT("B"), md_bitset_range(0, 5), MD_GROUP_ORIGIN_GIVEN);
    EXPECT_EQ(0u, md_edr_system_infer_group_roles(&sys, terms, 4));
    // 'rest' of nothing: A holds every atom
    md_system_group_add(&sys, MD_STR_LIT("A"), md_bitset_range(0, 10), MD_GROUP_ORIGIN_GIVEN);
    EXPECT_EQ(0u, md_edr_system_infer_group_roles(&sys, terms, 4));
    EXPECT_EQ(2u, sys.group.count);
    md_system_free(&sys);

    // Overlapping groups, of another index file than the run's
    md_system_t ov = { .alloc = alloc };
    ov.atom.count = 10;
    md_system_group_add(&ov, MD_STR_LIT("A"), md_bitset_range(0, 6), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&ov, MD_STR_LIT("B"), md_bitset_range(4, 8), MD_GROUP_ORIGIN_GIVEN);
    const md_str_t ab[] = { MD_STR_LIT("LJ-SR:A-A"), MD_STR_LIT("LJ-SR:A-B"), MD_STR_LIT("LJ-SR:B-B") };
    EXPECT_EQ(0u, md_edr_system_infer_group_roles(&ov, ab, 3));
    size_t r_n;
    const uint32_t* r = md_system_group_role_order(&ov.group, MD_GROUP_ROLE_ENERGY, &r_n);
    EXPECT_EQ(0u, r_n);
    md_system_free(&ov);
}

// Names with '-': the terms of a group with itself give them whole, and with the role the pairs split right
UTEST(edr, infer_group_roles_dashes_and_tc) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    const uint32_t protein   = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("Protein"),     md_bitset_range(0, 12), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t h_sol     = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("H-SOL"),       md_bitset_range(5, 50), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t protein_h = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("Protein-H"),   md_bitset_range(0, 10), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t sol       = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("SOL"),         md_bitset_range(10, 50), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t non_prot  = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("non-Protein"), md_bitset_range(12, 100), MD_GROUP_ORIGIN_GIVEN);
    const md_str_t terms[] = {
        MD_STR_LIT("Coul-SR:Protein-H-Protein-H"), MD_STR_LIT("LJ-SR:Protein-H-Protein-H"),
        MD_STR_LIT("Coul-SR:Protein-H-SOL"), MD_STR_LIT("LJ-SR:Protein-H-SOL"),
        MD_STR_LIT("Coul-SR:Protein-H-rest"), MD_STR_LIT("Coul-SR:SOL-SOL"), MD_STR_LIT("Coul-SR:SOL-rest"), MD_STR_LIT("Coul-SR:rest-rest"),
        MD_STR_LIT("T-Protein"), MD_STR_LIT("T-non-Protein"), MD_STR_LIT("Lamb-Protein"), MD_STR_LIT("Lamb-non-Protein"),
    };
    // Without the role the first split of two groups is taken: the decoys
    md_edr_term_groups_t tg;
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-H-SOL")));
    EXPECT_EQ(protein, tg.group[0]);
    EXPECT_EQ(h_sol, tg.group[1]);

    EXPECT_EQ(2u, md_edr_system_infer_group_roles(&sys, terms, MD_COUNTOF(terms)));
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-H-SOL")));
    EXPECT_EQ(protein_h, tg.group[0]);
    EXPECT_EQ(sol, tg.group[1]);
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-H-rest")));
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(50, 100), sys.group.atoms[tg.group[1]]));
    size_t tc_n;
    const uint32_t* tc = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &tc_n);
    ASSERT_EQ(2u, tc_n);
    EXPECT_EQ(protein, tc[0]);
    EXPECT_EQ(non_prot, tc[1]);
    md_system_free(&sys);
}

// T-rest alone is an mdp which named no tc-grps: every atom in one 'rest', a role a system does not have (as a tpr
// gives none). Nor is a term of 'rest' the 'rest' of another role, which is other atoms.
UTEST(edr, infer_group_roles_rest_alone) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(0, 30), MD_GROUP_ORIGIN_GIVEN);
    const md_str_t terms[] = {
        MD_STR_LIT("Coul-SR:Protein-Protein"), MD_STR_LIT("Coul-SR:Protein-rest"), MD_STR_LIT("Coul-SR:rest-rest"),
        MD_STR_LIT("T-rest"), MD_STR_LIT("Lamb-rest"),
    };
    EXPECT_EQ(1u, md_edr_system_infer_group_roles(&sys, terms, MD_COUNTOF(terms)));
    size_t n;
    md_system_group_role_order(&sys.group, MD_GROUP_ROLE_TC, &n);
    EXPECT_EQ(0u, n);
    const uint32_t* er = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &n);
    ASSERT_EQ(2u, n);
    EXPECT_TRUE(md_bitset_equal(md_bitset_range(30, 100), sys.group.atoms[er[1]]));
    EXPECT_EQ(2u, sys.group.count);
    for (size_t i = 0; i < sys.group.count; ++i) EXPECT_EQ(0u, sys.group.roles[i] & (1u << MD_GROUP_ROLE_TC));

    // T-rest is of no group, not the energy groups' 'rest'; Coul-SR:Protein-rest is
    md_edr_term_groups_t tg;
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("T-rest")));
    EXPECT_FALSE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Lamb-rest")));
    ASSERT_TRUE(md_edr_term_groups(&tg, &sys, MD_STR_LIT("Coul-SR:Protein-rest")));
    EXPECT_EQ(er[1], tg.group[1]);
    md_system_free(&sys);
}

// The energy file after an index file: md_edr_system_supplement sets the roles itself
UTEST(edr, supplement_infers_group_roles) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    md_system_group_add(&sys, MD_STR_LIT("CA"),      md_bitset_range(0, 5), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("Protein"), md_bitset_range(5, 30), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("AIN"),     md_bitset_range(30, 40), MD_GROUP_ORIGIN_GIVEN);
    md_system_group_add(&sys, MD_STR_LIT("SOL"),     md_bitset_range(40, 80), MD_GROUP_ORIGIN_GIVEN);
    ASSERT_TRUE(md_edr_system_supplement_from_file(&sys, MD_STR_LIT(MD_UNITTEST_DATA_DIR "/inside-md-pullout.edr"), &(md_load_desc_t){ .run = MD_STR_LIT("run/md") }));
    size_t r_n;
    const uint32_t* r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    EXPECT_EQ(5u, r_n);

    // And from the run's terms, for an index file added after the energy file
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, NULL, 0);
    r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    EXPECT_EQ(0u, r_n);
    EXPECT_EQ(1u, md_edr_system_infer_group_roles_of_run(&sys, MD_STR_LIT("run/md")));
    r = md_system_group_role_order(&sys.group, MD_GROUP_ROLE_ENERGY, &r_n);
    EXPECT_EQ(5u, r_n);
    md_system_free(&sys);
}

UTEST(edr, terms_groups) {
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t sys = { .alloc = alloc };
    sys.atom.count = 100;
    const uint32_t a = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("A"), md_bitset_range(0, 10), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t b = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("B"), md_bitset_range(10, 20), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t c = (uint32_t)md_system_group_add(&sys, MD_STR_LIT("C"), md_bitset_range(20, 30), MD_GROUP_ORIGIN_GIVEN);
    const uint32_t eg[] = { a, b, c };
    md_system_group_set_role(&sys, MD_GROUP_ROLE_ENERGY, eg, 3);
    const md_str_t terms[] = { MD_STR_LIT("Coul-SR:B-B"), MD_STR_LIT("Potential"), MD_STR_LIT("Coul-SR:A-B"), MD_STR_LIT("LJ-SR:B-C"), MD_STR_LIT("LJ-SR:A-C") };
    uint32_t out[8];
    ASSERT_EQ(3u, md_edr_terms_groups(out, 8, &sys, terms, 5));
    EXPECT_EQ(b, out[0]);       // In the order the terms first name them
    EXPECT_EQ(a, out[1]);
    EXPECT_EQ(c, out[2]);
    EXPECT_EQ(0u, md_edr_terms_groups(out, 8, &sys, terms + 1, 1));
    md_system_free(&sys);
}
