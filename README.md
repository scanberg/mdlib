# mdlib

[![Windows (MSVC)](https://github.com/scanberg/mdlib/actions/workflows/windows.yml/badge.svg?branch=master)](https://github.com/scanberg/mdlib/actions/workflows/windows.yml)
[![Windows ARM64 (MSVC)](https://github.com/scanberg/mdlib/actions/workflows/windows-arm64.yml/badge.svg?branch=master)](https://github.com/scanberg/mdlib/actions/workflows/windows-arm64.yml)
[![Ubuntu 24.04 (GCC 13)](https://github.com/scanberg/mdlib/actions/workflows/ubuntu24.yml/badge.svg?branch=master)](https://github.com/scanberg/mdlib/actions/workflows/ubuntu24.yml)
[![Ubuntu 26.04](https://github.com/scanberg/mdlib/actions/workflows/ubuntu26.yml/badge.svg?branch=master)](https://github.com/scanberg/mdlib/actions/workflows/ubuntu26.yml)
[![MacOS (Clang)](https://github.com/scanberg/mdlib/actions/workflows/macos.yml/badge.svg?branch=master)](https://github.com/scanberg/mdlib/actions/workflows/macos.yml)

A C library for molecular dynamics and electronic structure: it reads the files, works out what they leave out, analyzes, evaluates orbitals and
densities, and draws the result. It is the foundation of [VIAMD](https://github.com/scanberg/viamd), and is used by
[OpenSpace](https://github.com/OpenSpace/OpenSpace) for its molecules.

It is made for programs that stay interactive with large systems. The work on coordinates is vectorized (SSE, AVX2, AVX-512 and NEON), orbitals and
densities are evaluated on the GPU where there is one, and trajectories are streamed from the disk.

## What is in it

| | |
|---|---|
| **Files** | The [formats](#formats) of GROMACS, Amber, CHARMM, NAMD, LAMMPS, VeloxChem and others, behind one table: `md_io.h` |
| **Systems** | Atoms, residues, chains and assemblies, and what is inferred of them: bonds and their orders, rings, aromaticity, molecules, backbones, secondary structure, lipids, and the beads of Martini: `md_system.h`, `md_infer.h` |
| **Analysis** | Contacts, hydrogen bonds, interactions, ring puckers, common substructures, superposition and RMSD, all with periodic cells, triclinic ones included: `src/analysis`, `core/md_geom.h` |
| **Electronic structure** | Gaussian type orbitals and densities, on the CPU and the GPU: values, gradients, electrostatic potentials, ELF, isosurfaces as meshes, and the critical points of a density: `src/qm` |
| **Drawing** | Ball and stick, licorice, space filling, ribbons, cartoons, surfaces, volumes, glyphs and labels, with ambient occlusion, shadows, transparency and optional ray tracing, in OpenGL 4.1, whose functions it loads itself (`md_gl_api.h`): `src/gfx` |
| **Scripting** | A language for selections, properties, distributions and volumes over a trajectory: see [VIAL in ten minutes](docs/vial_guide.md) |
| **GPU** | A thin layer over Vulkan and Metal for compute and drawing: `core/md_gpu.h` |

## An example

```c
#include <core/md_allocator.h>
#include <md_infer.h>
#include <md_io.h>
#include <md_system.h>

#include <stdio.h>

int main(int argc, char** argv) {
    md_str_t path = md_str_from_cstr(argc > 1 ? argv[1] : "");

    md_system_t       sys   = { .alloc = md_get_heap_allocator() };
    md_system_state_t state = { .alloc = md_get_heap_allocator() };

    // The reader of its format, told by the extension and the contents
    const md_io_format_info_t* format = md_io_format_info(md_io_format_from_file(path));
    if (!format->system_init || !format->system_init(&sys, &state, path, NULL)) return 1;

    // Bonds, molecules, rings, backbones and what else a file leaves out
    md_system_infer(&sys, &state, NULL);

    printf("%s: %zu atoms, %zu residues, %zu bonds\n", format->name.ptr, sys.atom.count, sys.residue.count, sys.bond.count);

    md_system_state_free(&state);
    md_system_free(&sys);
    return 0;
}
```

```cmake
set(CMAKE_C_STANDARD 17)
add_subdirectory(mdlib)
target_link_libraries(example PRIVATE mdlib)
```

Or install it, with `cmake --install`, and use `find_package(mdlib CONFIG REQUIRED)` and `mdlib::mdlib`.

## Formats

| | Structure | Trajectory | Other |
|---|---|---|---|
| General | pdb, mmCIF, xyz, xmol, arc, ASE traj, H5MD\* | pdb, xyz, xmol, arc, ASE traj, H5MD\* | csv, xvg |
| GROMACS | gro, tpr | xtc, trr | itp, top, ndx, edr |
| Amber | prmtop, rst7, inpcrd, ncrst | NetCDF | mdout, mden |
| CHARMM, NAMD | psf, coor | dcd | |
| LAMMPS | data | lammpstrj | |
| Electronic structure | VeloxChem\*, Molden, TREXIO\* | | cube |

\* These need HDF5, see below.

## Building

It needs CMake 3.27 and a C17 compiler. MSVC 2022 (x64 and ARM64), GCC 13 and newer, and the Clang of macOS are tested with every push.

```
git clone --recurse-submodules https://github.com/scanberg/mdlib
cd mdlib
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release
```

The submodule `test_data` is only for the tests.

| Option | Default | |
|---|---|---|
| `MD_ENABLE_GPU` | `ON` | Compute and drawing by Vulkan, or by Metal on macOS, where it is always on |
| `MD_ENABLE_HDF5` | `OFF` | The readers of VeloxChem, TREXIO and H5MD |
| `MD_ENABLE_AVX2`, `MD_ENABLE_AVX512`, `MD_ENABLE_FMA` | as the processor has it | The instructions that it is built for |
| `MD_UNITTEST`, `MD_BENCHMARK` | `ON` | The tests and the benchmarks |

## Dependencies

Without the GPU and HDF5 there is nothing to install: what it needs is in `ext`. All of it is under permissive licenses, which
are beside it or in its sources.

**In the repository**

| | For | License |
|---|---|---|
| [SIMDe](https://github.com/simd-everywhere/simde) | The vector instructions, on any processor | MIT |
| [xxHash](https://github.com/Cyan4973/xxHash) | Hashing | BSD-2-Clause |
| [DejaVu](https://dejavu-fonts.github.io) | The small font of labels | Bitstream Vera |
| [VeloxChem](https://veloxchem.org) | Basis sets, and how their functions are normalized | BSD-3-Clause |

Some procedures are derived from [FastLZ](https://github.com/ariya/FastLZ) (MIT), [fast_float](https://github.com/fastfloat/fast_float) (MIT),
[meshoptimizer](https://github.com/zeux/meshoptimizer) (MIT), [Mol*](https://github.com/molstar/molstar) (MIT),
Playdead's [temporal antialiasing](https://github.com/playdeadgames/temporal) (MIT), [libdivide](https://libdivide.com) (zlib), xdrfile of GROMACS
(BSD-2-Clause), and NVIDIA's FXAA and `gl_ssao` sample (their own, as permissive), and color maps are those of
[ImPlot](https://github.com/epezent/implot) (MIT). Their notices, which come with what is built with mdlib, are in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

The tests use [utest.h](https://github.com/sheredom/utest.h) (public domain), and compare the reader of xtc files with
[xdrfile](https://github.com/wesbarnett/libxdrfile) (BSD-2-Clause), which is in `ext/xtc` and not in the library.

**Fetched by CMake, for the GPU**

| | For | License |
|---|---|---|
| [Slang](https://github.com/shader-slang/slang) | Compiles the shaders. It is not in what is built | Apache-2.0 with LLVM exception |
| [volk](https://github.com/zeux/volk) | Loads Vulkan, which a program runs without if it is not there | MIT |
| [Vulkan-Headers](https://github.com/KhronosGroup/Vulkan-Headers) | Where no Vulkan SDK is found | Apache-2.0 or MIT |

**To be installed, for `MD_ENABLE_HDF5`**

[HDF5](https://www.hdfgroup.org/solutions/hdf5/) and [zlib](https://zlib.net). If `VCPKG_ROOT` is set, [vcpkg](https://vcpkg.io) gets both as `vcpkg.json` says.

## How it is organized

The sources are in a folder of `src` for each layer, which depends only on those before it:

| | |
|---|---|
| `core` | Memory, strings, files, parsing, math, Fourier transforms, coordinates and cells, the GPU |
| `system` | A system, and all that is inferred of it |
| `analysis` | Contacts, hydrogen bonds, ring puckers, substructures |
| `qm` | Orbitals, densities and the topology of fields |
| `io` | The formats and their table |
| `gfx` | Drawing |
| `script`, `vial` | The script languages |

Three things are the same everywhere:

- **Memory** comes from an allocator that the caller gives.
- **Threads** are the caller's. mdlib starts none, and takes an executor where its work can be divided: [threading](docs/threading.md).
- **Failure** is a `bool`, with the reason in the log, where the caller can do something about it: [failure](docs/failure.md).

The documentation of a procedure is in its header.

## Documents

- [VIAL in ten minutes](docs/vial_guide.md), its [reference](docs/vial_reference.md) and its [design](docs/vial_design.md)
- [Reference of the first script language](docs/script_reference.md), `md_script.h`
- [Threads](docs/threading.md) and [failure](docs/failure.md)

## License

MIT, see [LICENSE](LICENSE), and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for what is derived from others.
