#include "utest.h"
#include <string.h>
#include <stdio.h>

#include <md_io.h>
#include <md_run.h>
#include <md_system.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_file.h>
#include <core/md_path.h>
#include <core/md_str.h>

// Every format has a name and the extension it is known by, which gives the format back; what its flags say it holds,
// it has a reader of where it is built in.
UTEST(io, format_table) {
    EXPECT_FALSE(md_io_format_available(MD_IO_FORMAT_UNKNOWN));
    EXPECT_EQ(md_io_format_info(MD_IO_FORMAT_UNKNOWN), md_io_format_info(MD_IO_FORMAT_COUNT));
    for (int i = 1; i < MD_IO_FORMAT_COUNT; ++i) {
        const md_io_format_t format = (md_io_format_t)i;
        const md_io_format_info_t* f = md_io_format_info(format);
        EXPECT_FALSE(md_str_empty(f->name));
        EXPECT_FALSE(md_str_empty(f->ext));
        EXPECT_EQ(format, md_io_format_from_ext(f->ext));
        if (!md_io_format_available(format)) continue;
        if (f->flags & MD_IO_FLAG_SYSTEM)       EXPECT_TRUE(f->system_init != NULL);
        if (f->flags & MD_IO_FLAG_SUPPLEMENT)   EXPECT_TRUE(f->supplement != NULL);
        if (f->flags & MD_IO_FLAG_COORDINATES)  EXPECT_TRUE(f->state_init != NULL);
        if (f->flags & MD_IO_FLAG_TEMPORAL)     EXPECT_TRUE((f->flags & MD_IO_FLAG_SUPPLEMENT) != 0);
        if (f->flags & MD_IO_FLAG_NEEDS_COORDINATES) EXPECT_TRUE(f->atom_count != NULL);
    }
#if MD_HDF5
    EXPECT_TRUE(md_io_format_available(MD_IO_FORMAT_H5MD));
#else
    EXPECT_FALSE(md_io_format_available(MD_IO_FORMAT_VLX));
    EXPECT_FALSE(md_io_format_available(MD_IO_FORMAT_TREXIO));
    EXPECT_FALSE(md_io_format_available(MD_IO_FORMAT_H5MD));
#endif
}

UTEST(io, format_from_ext) {
    EXPECT_EQ(MD_IO_FORMAT_PDB, md_io_format_from_ext(MD_STR_LIT("PDB")));
    EXPECT_EQ(MD_IO_FORMAT_ITP, md_io_format_from_ext(MD_STR_LIT("top")));
    EXPECT_EQ(MD_IO_FORMAT_AMBER_PRMTOP, md_io_format_from_ext(MD_STR_LIT("parm7")));
    EXPECT_EQ(MD_IO_FORMAT_AMBER_RESTART, md_io_format_from_ext(MD_STR_LIT("inpcrd")));
    EXPECT_EQ(MD_IO_FORMAT_AMBER_RESTART, md_io_format_from_ext(MD_STR_LIT("ncrst")));
    EXPECT_EQ(MD_IO_FORMAT_AMBER_NETCDF, md_io_format_from_ext(MD_STR_LIT("ncdf")));
    EXPECT_EQ(MD_IO_FORMAT_AMBER_ENERGY, md_io_format_from_ext(MD_STR_LIT("mden")));
    EXPECT_EQ(MD_IO_FORMAT_UNKNOWN, md_io_format_from_ext(MD_STR_LIT("")));
    EXPECT_EQ(MD_IO_FORMAT_UNKNOWN, md_io_format_from_ext(MD_STR_LIT("docx")));
}

UTEST(io, format_from_file) {
    static const struct { const char* file; md_io_format_t format; } files[] = {
        { MD_UNITTEST_DATA_DIR "/1ALA-560ns.pdb",                MD_IO_FORMAT_PDB },
        { MD_UNITTEST_DATA_DIR "/centered.gro",                  MD_IO_FORMAT_GRO },
        { MD_UNITTEST_DATA_DIR "/1fez.cif",                      MD_IO_FORMAT_MMCIF },
        { MD_UNITTEST_DATA_DIR "/catalyst.xtc",                  MD_IO_FORMAT_XTC },
        { MD_UNITTEST_DATA_DIR "/tryptophan-md.trr",             MD_IO_FORMAT_TRR },
        { MD_UNITTEST_DATA_DIR "/C60-Ih.xyz",                    MD_IO_FORMAT_XYZ },
        { MD_UNITTEST_DATA_DIR "/40-40-2-ddba-dyna.xmol",        MD_IO_FORMAT_XMOL },
        { MD_UNITTEST_DATA_DIR "/ch4.arc",                       MD_IO_FORMAT_ARC },
        { MD_UNITTEST_DATA_DIR "/Water_Ethane_Cubic_Init.data",  MD_IO_FORMAT_LAMMPS_DATA },
        { MD_UNITTEST_DATA_DIR "/cubic_standardASCII.lammpstrj", MD_IO_FORMAT_LAMMPS_TRJ },
        { MD_UNITTEST_DATA_DIR "/ener.edr",                      MD_IO_FORMAT_EDR },
        { MD_UNITTEST_DATA_DIR "/energy.xvg",                    MD_IO_FORMAT_XVG },
        { MD_UNITTEST_DATA_DIR "/molden/h2o_ccpvdz.molden",      MD_IO_FORMAT_MOLDEN },
        { MD_UNITTEST_DATA_DIR "/h5md/peptide_tip3p.tpr",        MD_IO_FORMAT_TPR },
    };
    for (size_t i = 0; i < MD_COUNTOF(files); ++i) {
        EXPECT_EQ(files[i].format, md_io_format_from_file(md_str_from_cstr(files[i].file)));
    }
    EXPECT_EQ(MD_IO_FORMAT_UNKNOWN, md_io_format_from_file(MD_STR_LIT("")));
}

static bool io_write_text(md_str_t path, const char* text) {
    md_file_t f = {0};
    if (!md_file_open(&f, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) return false;
    md_file_write(f, text, strlen(text));
    md_file_close(&f);
    return true;
}

static const char* io_psf_text =
    "PSF EXT\n"
    "\n"
    "         1 !NTITLE\n"
    " REMARKS a water\n"
    "\n"
    "         3 !NATOM\n"
    "         1 WAT      1        TIP3     OH2      OT      -0.834000       15.9994           0\n"
    "         2 WAT      1        TIP3     H1       HT       0.417000        1.0080           0\n"
    "         3 WAT      1        TIP3     H2       HT       0.417000        1.0080           0\n"
    "\n"
    "         2 !NBOND: bonds\n"
    "         1         2         1         3\n"
    "\n";

// The contents tell what the name does not: a PSF file without an extension
UTEST(io, format_from_contents) {
    const md_str_t psf = MD_STR_LIT("md_unittest_io_topology");
    ASSERT_TRUE(io_write_text(psf, io_psf_text));
    EXPECT_EQ(MD_IO_FORMAT_PSF, md_io_format_from_file(psf));
    const md_io_format_info_t* f = md_io_format_info(MD_IO_FORMAT_PSF);
    EXPECT_EQ(3u, f->atom_count(psf));

    // The table's reader of it, as an application would call it
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_system_t sys = { .alloc = arena };
    md_system_state_t state = { .alloc = arena };
    EXPECT_TRUE(f->system_init(&sys, &state, psf, NULL));
    EXPECT_EQ(3u, sys.atom.count);
    EXPECT_EQ(2u, md_bond_list_count(&sys.given_bond));
    md_arena_allocator_destroy(arena);
    remove(psf.ptr);
}

static const char* io_rst7_text =
    "water\n"
    "     3\n"
    "   1.0000000   1.0000000   1.0000000   1.9572000   1.0000000   1.0000000\n"
    "   0.7600000   1.9260000   1.0000000\n";

static const char* io_pdb_text =
    "ATOM      1  O   WAT     1       2.000   2.000   2.000  1.00  0.00           O\n"
    "ATOM      2  H1  WAT     1       2.957   2.000   2.000  1.00  0.00           H\n"
    "ATOM      3  H2  WAT     1       1.760   2.926   2.000  1.00  0.00           H\n"
    "END\n";

// In another order than that of the atoms, as LAMMPS writes them
static const char* io_lammpstrj_text =
    "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\nITEM: ATOMS id type x y z\n"
    "2 2 3.957 3.0 3.0\n1 1 3.0 3.0 3.0\n3 2 2.76 3.926 3.0\n"
    "ITEM: TIMESTEP\n100\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\nITEM: ATOMS id type x y z\n"
    "1 1 3.5 3.0 3.0\n2 2 4.457 3.0 3.0\n3 2 3.26 3.926 3.0\n";

static bool io_write_namdbin(md_str_t path) {
    const int32_t count = 3;
    const double  xyz[9] = {4.0, 4.0, 4.0, 4.957, 4.0, 4.0, 3.76, 4.926, 4.0};
    md_file_t f = {0};
    if (!md_file_open(&f, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) return false;
    md_file_write(f, &count, sizeof(count));
    md_file_write(f, xyz, sizeof(xyz));
    md_file_close(&f);
    return true;
}

#define IO_PSF       "md_unittest_io_water.psf"
#define IO_RST7      "md_unittest_io_water.rst7"
#define IO_PDB       "md_unittest_io_water.pdb"
#define IO_LAMMPSTRJ "md_unittest_io_water.lammpstrj"
#define IO_COOR      "md_unittest_io_water.coor"
#define IO_TEXT      "md_unittest_io_water.docx"

static bool io_write_waters(void) {
    return io_write_text(MD_STR_LIT(IO_PSF), io_psf_text) && io_write_text(MD_STR_LIT(IO_RST7), io_rst7_text) && io_write_text(MD_STR_LIT(IO_PDB), io_pdb_text) &&
           io_write_text(MD_STR_LIT(IO_LAMMPSTRJ), io_lammpstrj_text) && io_write_namdbin(MD_STR_LIT(IO_COOR)) && io_write_text(MD_STR_LIT(IO_TEXT), "Water\n");
}

static void io_remove_waters(void) {
    static const char* files[] = { IO_PSF, IO_RST7, IO_PDB, IO_LAMMPSTRJ, IO_LAMMPSTRJ ".cache", IO_COOR, IO_TEXT };
    for (size_t i = 0; i < MD_COUNTOF(files); ++i) remove(files[i]);
}

// A topology and its coordinates, from each kind of file that can have them
UTEST(io, coordinates_of_another_file) {
    io_remove_waters();
    ASSERT_TRUE(io_write_waters());
    static const struct { const char* file; float x; double cell; } files[] = {
        { IO_RST7,      1.0f, 30.0 },       // A restart without a cell: that of the state stays
        { IO_PDB,       2.0f, 30.0 },
        { IO_LAMMPSTRJ, 3.0f, 20.0 },       // The first of its two frames, and the cell of it
        { IO_COOR,      4.0f, 30.0 },
    };
    md_allocator_i* heap = md_get_heap_allocator();
    const md_load_desc_t desc = { .format = MD_STR_INIT("full"), .flags = MD_LOAD_FLAG_DISABLE_CACHE_WRITE };
    md_system_t       sys   = { .alloc = heap };
    md_system_state_t state = { .alloc = heap };
    ASSERT_TRUE(md_io_format_info(MD_IO_FORMAT_PSF)->system_init(&sys, &state, MD_STR_LIT(IO_PSF), NULL));
    for (size_t i = 0; i < MD_COUNTOF(files); ++i) {
        state.unitcell = md_unitcell_from_extent(30.0, 30.0, 30.0);
        state.frame    = 7.0;
        ASSERT_TRUE(md_io_state_init_from_file(&state, md_str_from_cstr(files[i].file), sys.atom.count, &desc));
        ASSERT_EQ(3u, state.num_atoms);
        const float want[3][3] = { {0.0f, 0.0f, 0.0f}, {0.957f, 0.0f, 0.0f}, {-0.24f, 0.926f, 0.0f} };
        for (int a = 0; a < 3; ++a) for (int k = 0; k < 3; ++k) EXPECT_NEAR(files[i].x + want[a][k], state.xyz[a].elem[k], 1e-3f);
        EXPECT_NEAR(files[i].cell, state.unitcell.x, 1e-4);
        EXPECT_FALSE(md_state_has_frame(&state));
        EXPECT_TRUE(state.alloc == heap);
    }
    // The index of a trajectory is left beside it unless that is not wanted
    EXPECT_FALSE(md_path_is_valid(MD_STR_LIT(IO_LAMMPSTRJ ".cache")));
    ASSERT_TRUE(md_io_state_init_from_file(&state, MD_STR_LIT(IO_LAMMPSTRJ), sys.atom.count, NULL));
    EXPECT_TRUE(md_path_is_valid(MD_STR_LIT(IO_LAMMPSTRJ ".cache")));

    // The system was not needed for it
    EXPECT_EQ(3u, sys.atom.count);
    EXPECT_EQ(2u, md_bond_list_count(&sys.given_bond));
    md_system_state_free(&state);
    md_system_free(&sys);
    io_remove_waters();
}

// What has none, or those of another number of atoms, changes nothing
UTEST(io, coordinates_that_do_not_fit) {
    ASSERT_TRUE(io_write_waters());
    md_system_state_t state = { .alloc = md_get_heap_allocator() };
    ASSERT_TRUE(md_io_state_init_from_file(&state, MD_STR_LIT(IO_PDB), 3, NULL));
    state.unitcell = md_unitcell_from_extent(30.0, 30.0, 30.0);
    const md_float3_t* xyz = state.xyz;
    const md_load_desc_t desc = { .flags = MD_LOAD_FLAG_DISABLE_CACHE_WRITE };

    static const struct { const char* file; size_t count; } wrong[] = {
        { IO_RST7, 4 }, { IO_PDB, 4 }, { IO_LAMMPSTRJ, 4 }, { IO_COOR, 4 },
        { IO_RST7, 2 }, { IO_PDB, 2 }, { IO_LAMMPSTRJ, 2 }, { IO_COOR, 2 }, { IO_PDB, 0 }, { IO_LAMMPSTRJ, 0 },
        { IO_PSF, 3 }, { IO_TEXT, 3 }, { "md_unittest_io_nothing.pdb", 3 }, { "md_unittest_io_nothing.dcd", 3 }, { "", 3 },
        { MD_UNITTEST_DATA_DIR "/ener.edr", 3 },
    };
    for (size_t i = 0; i < MD_COUNTOF(wrong); ++i) {
        EXPECT_FALSE(md_io_state_init_from_file(&state, md_str_from_cstr(wrong[i].file), wrong[i].count, &desc));
        ASSERT_TRUE(state.xyz == xyz);
        ASSERT_EQ(3u, state.num_atoms);
        EXPECT_NEAR(2.957f, state.xyz[1].x, 1e-3f);
        EXPECT_NEAR(30.0, state.unitcell.x, 1e-6);
    }
    md_system_state_t nowhere = {0};
    EXPECT_FALSE(md_io_state_init_from_file(&nowhere, MD_STR_LIT(IO_PDB), 3, &desc));
    md_system_state_free(&state);
    io_remove_waters();
}

// The first frame of trajectories as programs write them: what a run of the file gives
UTEST(io, coordinates_of_a_trajectory) {
    static const struct { const char* top; const char* traj; size_t frames; } files[] = {
        { MD_UNITTEST_DATA_DIR "/catalyst.gro",      MD_UNITTEST_DATA_DIR "/catalyst.xtc",      501 },
        { MD_UNITTEST_DATA_DIR "/tryptophan-md.gro", MD_UNITTEST_DATA_DIR "/tryptophan-md.trr", 101 },
    };
    const md_str_t run = MD_STR_LIT("run/test");
    const md_str_t paths[] = { MD_STR_LIT("atom/position"), MD_STR_LIT("unitcell") };
    const md_load_desc_t desc = { .flags = MD_LOAD_FLAG_DISABLE_CACHE_WRITE };
    for (size_t i = 0; i < MD_COUNTOF(files); ++i) {
        md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
        const md_str_t top = md_str_from_cstr(files[i].top), traj = md_str_from_cstr(files[i].traj);
        md_system_t sys = { .alloc = arena };
        md_system_state_t state = { .alloc = arena }, want = { .alloc = arena };
        ASSERT_TRUE(md_io_format_info(MD_IO_FORMAT_GRO)->system_init(&sys, &state, top, NULL));
        ASSERT_TRUE(md_io_state_init_from_file(&state, traj, sys.atom.count, &desc));

        md_run_info_t info;
        EXPECT_FALSE(md_run_info(&info, &sys, run));
        ASSERT_TRUE(md_io_format_info(md_io_format_from_file(traj))->publish_run(&sys, traj, run, &desc));
        ASSERT_TRUE(md_run_info(&info, &sys, run));
        EXPECT_EQ(files[i].frames, info.num_frames);
        EXPECT_EQ(sys.atom.count, info.num_atoms);
        EXPECT_LT(info.time[0], info.time[info.num_frames - 1]);
        EXPECT_TRUE(md_unit_equal(md_unit_picosecond(), info.time_unit));
        ASSERT_TRUE(md_system_state_init(&want, sys.atom.count));
        md_system_extract_t* ex = md_system_extract_begin(&sys, run, paths, 2, arena);
        ASSERT_TRUE(ex != NULL);
        ASSERT_TRUE(md_system_extract_frame(ex, 0, &want));
        md_system_extract_end(ex);

        ASSERT_EQ(sys.atom.count, state.num_atoms);
        EXPECT_EQ(0, memcmp(want.xyz, state.xyz, sys.atom.count * sizeof(md_float3_t)));
        EXPECT_GT(state.unitcell.x, 0.0);
        EXPECT_NEAR(want.unitcell.x, state.unitcell.x, 1e-6);
        EXPECT_NEAR(want.unitcell.z, state.unitcell.z, 1e-6);
        md_arena_allocator_destroy(arena);
    }
}
