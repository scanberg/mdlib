cmake_minimum_required(VERSION 3.27)

# Use VCPKG to find and resolve HDF5-static on windows mainly, so we need to check for that before the project() call
include(cmake/CheckVCPKG.cmake)

project(mdlib LANGUAGES C)

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
if (CMAKE_COMPILER_IS_GNUCC)
  set(CMAKE_C_STANDARD 23)
  set(CMAKE_C_EXTENSIONS ON)
endif()

include(CMakeDependentOption)
include(cmake/FindAVX.cmake)
include(cmake/Common.cmake)

# Options
option(MD_UNITTEST "Enable unittests" ON)
option(MD_BENCHMARK "Enable benchmarks" ON)
option(MD_LINK_STDLIB_STATIC "Link against static stdlibs (with MSVC unless CMAKE_MSVC_RUNTIME_LIBRARY says which)" ON)

if (APPLE)
  set(MD_ENABLE_GPU ON CACHE INTERNAL "GPU acceleration is required on Apple")
  enable_language(OBJC)
else()
  option(MD_ENABLE_GPU "Enable GPU acceleration (Vulkan; the headers and loader are fetched where no SDK is found)" ON)
endif()

option(MD_ENABLE_AVX "Enable AVX extensions" ${HAVE_AVX_EXTENSIONS})
option(MD_ENABLE_AVX2 "Enable AVX2 extensions" ${HAVE_AVX2_EXTENSIONS})
option(MD_ENABLE_AVX512 "Enable AVX512 extensions" ${HAVE_AVX512_EXTENSIONS})
cmake_dependent_option(MD_ENABLE_FMA "Enable FMA extensions" ON "HAVE_FMA_EXTENSIONS" OFF)
option(MD_FORCE_ASSERTIONS "Force assertions" OFF)
option(MD_VIAL_FUZZ "Build fuzz_vial, the fuzzer of VIAL: libFuzzer with ASan and UBSan with clang, a mutator of its own elsewhere" OFF)
# The readers of the HDF5 based formats come as one: they share the one dependency, and a build that
# has HDF5 has no reason to leave any of them out. Compiled in, they define MD_HDF5.
option(MD_ENABLE_HDF5 "Enable the HDF5 based readers: VeloxChem, TREXIO and H5MD (requires HDF5)" OFF)

set(MD_FLAGS)
set(MD_FLAGS_EXT)
set(MD_FLAGS_REL)
set(MD_FLAGS_DEB)
set(MD_FLAGS_AVX)

set(MD_LINK_FLAGS)
set(MD_LINK_FLAGS_REL)
set(MD_LINK_FLAGS_DEB)
set(MD_LIBS)
set(MD_PROPERTIES)

set(MD_DEFINES)

file(GLOB_RECURSE EXT_FILES ext/*)
list(FILTER EXT_FILES EXCLUDE REGEX "/ext/xtc/")    # For the tests alone (md_xdrfile)
file(GLOB_RECURSE PROJ_FILES cmake/*)

# The sources are in a folder of src/ per layer, each depending only on the layers below it:
#
#   core      memory, strings, files, parsing, math, the geometry of coordinates and cells, the GPU
#   system    a system: its atoms, bonds, residues, molecules, and all that is inferred of them, chemistry included
#   analysis  contacts, hydrogen bonds, ring puckers, common substructures
#   qm        orbitals, densities and the topology of fields
#   io        the formats and their table (md_io.h)
#   gfx       drawing a system (GL)
#   script    the script language, and VIAL (src/vial)
#
# analysis, qm and gfx depend on system, io on system and qm, script on analysis and io. Nothing checks it: a header of
# a layer above is not to be included below it. The headers of core are included with the folder, <core/md_str.h>,
# the others without, <md_pdb.h>: every folder is on the include path.

set(MD_CORE_FILES
  src/core/md_allocator.c
  src/core/md_allocator.h
  src/core/md_arena_allocator.c
  src/core/md_arena_allocator.h
  src/core/md_array.h
  src/core/md_base64.c
  src/core/md_base64.h
  src/core/md_bitset.c
  src/core/md_bitset.h
  src/core/md_colormap.c
  src/core/md_colormap.h
  src/core/md_common.c
  src/core/md_common.h
  src/core/md_compiler.h
  src/core/md_executor.h
  src/core/md_fft.c
  src/core/md_fft.h
  src/core/md_file.h
  src/core/md_format.h
  src/core/md_geom.c
  src/core/md_geom.h
  src/core/md_gpu.h
  src/core/md_gpu_pieces.h
  src/core/md_grid.c
  src/core/md_grid.h
  src/core/md_handle.c
  src/core/md_handle.h
  src/core/md_hash.c
  src/core/md_hash.h
  src/core/md_transfer_function.c
  src/core/md_transfer_function.h
  src/core/md_xxhash.h
  src/core/md_json.c
  src/core/md_json.h
  src/core/md_linalg.c
  src/core/md_linalg.h
  src/core/md_log.c
  src/core/md_log.h
  src/core/md_lru_cache.inl
  src/core/md_name.h
  src/core/md_os.c
  src/core/md_os.h
  src/core/md_pack.c
  src/core/md_pack.h
  src/core/md_pair_frames.c
  src/core/md_pair_frames.h
  src/core/md_parse.c
  src/core/md_parse.h
  src/core/md_parse_simd.h
  src/core/md_path.c
  src/core/md_path.h
  src/core/md_point_field.c
  src/core/md_point_field.h
  src/core/md_platform.h
  src/core/md_reader.c
  src/core/md_reader.h
  src/core/md_simd.h
  src/core/md_sort.c
  src/core/md_sort.h
  src/core/md_spatial_acc.c
  src/core/md_spatial_acc.h
  src/core/md_sphere_union.c
  src/core/md_sphere_union.h
  src/core/md_str.h
  src/core/md_str_source.c
  src/core/md_str_source.h
  src/core/md_tracking_allocator.c
  src/core/md_tracking_allocator.h
  src/core/md_unit.c
  src/core/md_unit.h
  src/core/md_unitcell.c
  src/core/md_unitcell.h
  src/core/md_vec.h
  src/core/md_vec_math.c
  src/core/md_vec_math.h
  src/core/md_writer.c
  src/core/md_writer.h
)

set(MD_SYSTEM_FILES
  src/system/md_assembly.h
  src/system/md_atom.c
  src/system/md_atom.h
  src/system/md_attributes.c
  src/system/md_attributes.h
  src/system/md_attributes_internal.h
  src/system/md_backbone.c
  src/system/md_backbone.h
  src/system/md_bond.c
  src/system/md_bond.h
  src/system/md_chem.c
  src/system/md_chem.h
  src/system/md_color.c
  src/system/md_color.h
  src/system/md_dssp.c
  src/system/md_dssp.h
  src/system/md_dssp_cg.inl
  src/system/md_element.c
  src/system/md_element.h
  src/system/md_fragment.c
  src/system/md_fragment.h
  src/system/md_gmx_restypes.inl
  src/system/md_group.h
  src/system/md_hierarchy.c
  src/system/md_hierarchy.h
  src/system/md_infer.c
  src/system/md_infer.h
  src/system/md_infer_internal.h
  src/system/md_infer_profile.h
  src/system/md_lipid.c
  src/system/md_lipid.h
  src/system/md_martini.c
  src/system/md_martini_db.inl
  src/system/md_match.c
  src/system/md_match.h
  src/system/md_monomer.c
  src/system/md_monomer.h
  src/system/md_nonbonded.c
  src/system/md_nonbonded.h
  src/system/md_ring.c
  src/system/md_ring.h
  src/system/md_run.h
  src/system/md_smiles.c
  src/system/md_smiles.h
  src/system/md_smiles_write.c
  src/system/md_system.c
  src/system/md_system.h
  src/system/md_system_fields.h
  src/system/md_system_state.h
  src/system/md_topology_build.c
  src/system/md_topology_build.h
  src/system/md_types.h
)

set(MD_ANALYSIS_FILES
  src/analysis/md_contact.c
  src/analysis/md_contact.h
  src/analysis/md_hbond.c
  src/analysis/md_hbond.h
  src/analysis/md_interaction.c
  src/analysis/md_interaction.h
  src/analysis/md_mcs.c
  src/analysis/md_mcs.h
  src/analysis/md_point_cloud.c
  src/analysis/md_point_cloud.h
  src/analysis/md_pucker.c
  src/analysis/md_pucker.h
  src/analysis/md_ses.c
  src/analysis/md_ses.h
)

set(MD_QM_FILES
  src/qm/md_gto.c
  src/qm/md_gto.h
  src/qm/md_gto_dmat.c
  src/qm/md_gto_dmat.h
  src/qm/md_gto_int.c
  src/qm/md_gto_int.h
  src/qm/md_gto_iso.c
  src/qm/md_gto_iso.h
  src/qm/md_gto_iso_gpu.inl
  src/qm/md_qm.c
  src/qm/md_qm.h
  src/qm/md_qm_ct.c
  src/qm/md_qm_ct.h
  src/qm/md_topo.c
  src/qm/md_topo.h
)

set(MD_IO_FILES
  src/io/md_amber_energy.c
  src/io/md_amber_energy.h
  src/io/md_amber_netcdf.c
  src/io/md_amber_netcdf.h
  src/io/md_amber_prmtop.c
  src/io/md_amber_prmtop.h
  src/io/md_amber_rst7.c
  src/io/md_amber_rst7.h
  src/io/md_ase_traj.c
  src/io/md_ase_traj.h
  src/io/md_csv.c
  src/io/md_csv.h
  src/io/md_cube.c
  src/io/md_cube.h
  src/io/md_dcd.c
  src/io/md_dcd.h
  src/io/md_edr.c
  src/io/md_edr.h
  src/io/md_gro.c
  src/io/md_gro.h
  src/io/md_io.c
  src/io/md_io.h
  src/io/md_itp.c
  src/io/md_itp.h
  src/io/md_lammps.c
  src/io/md_lammps.h
  src/io/md_mmcif.c
  src/io/md_mmcif.h
  src/io/md_molden.c
  src/io/md_molden.h
  src/io/md_namdbin.c
  src/io/md_namdbin.h
  src/io/md_ndx.c
  src/io/md_ndx.h
  src/io/md_pdb.c
  src/io/md_pdb.h
  src/io/md_pot.c
  src/io/md_pot.h
  src/io/md_psf.c
  src/io/md_psf.h
  src/io/md_tpr.c
  src/io/md_tpr.h
  src/io/md_trr.c
  src/io/md_trr.h
  src/io/md_vlx_basis.c
  src/io/md_vlx_basis.h
  src/io/md_xdr.h
  src/io/md_xtc.c
  src/io/md_xtc.h
  src/io/md_xvg.c
  src/io/md_xvg.h
  src/io/md_xyz.c
  src/io/md_xyz.h
)

set(MD_GFX_FILES
  src/gfx/md_camera.c
  src/gfx/md_camera.h
  src/gfx/md_gl.c
  src/gfx/md_gl_api.c
  src/gfx/md_gl_api.h
  src/gfx/md_gl.h
  src/gfx/md_gl_cartoon.c
  src/gfx/md_gl_cartoon_internal.h
  src/gfx/md_gl_cartoon_nucleobases.inl
  src/gfx/md_gl_gbuffer.c
  src/gfx/md_gl_gbuffer.h
  src/gfx/md_gl_glyph.c
  src/gfx/md_gl_glyph.h
  src/gfx/md_gl_label.c
  src/gfx/md_gl_label.h
  src/gfx/md_gl_list.c
  src/gfx/md_gl_list.h
  src/gfx/md_gl_mol.c
  src/gfx/md_gl_mol.h
  src/gfx/md_gl_post.c
  src/gfx/md_gl_post.h
  src/gfx/md_gl_rt.c
  src/gfx/md_gl_rt.h
  src/gfx/md_gl_rt_scene.c
  src/gfx/md_gl_rt_scene.h
  src/gfx/md_gl_surface.c
  src/gfx/md_gl_surface.h
  src/gfx/md_gl_util.c
  src/gfx/md_gl_util.h
  src/gfx/md_gl_volume.c
  src/gfx/md_gl_volume.h
  src/gfx/md_label.c
  src/gfx/md_label.h
  src/gfx/md_label_font.inl
  src/gfx/md_light.h
)

set(MD_SCRIPT_FILES
  src/script/md_filter.h
  src/script/md_script.c
  src/script/md_script.h
  src/script/md_script_complete.inl
  src/script/md_script_functions.inl
  src/script/md_vial.h
  src/vial/accum.c
  src/vial/accum.h
  src/vial/api.c
  src/vial/ast.h
  src/vial/builtins.c
  src/vial/builtins.h
  src/vial/check.c
  src/vial/check.h
  src/vial/diag.c
  src/vial/emit.c
  src/vial/eval.c
  src/vial/infer.c
  src/vial/infer.h
  src/vial/infer_comp.c
  src/vial/infer_defs.c
  src/vial/infer_geom.c
  src/vial/infer_internal.h
  src/vial/infer_math.c
  src/vial/infer_sets.c
  src/vial/infer_vol.c
  src/vial/interp.c
  src/vial/interp.h
  src/vial/ir.c
  src/vial/ir.h
  src/vial/kernels.c
  src/vial/kernels_builtins.c
  src/vial/lex.c
  src/vial/parse.c
  src/vial/passes.c
  src/vial/prelude.vial
  src/vial/rdf.c
  src/vial/select.c
  src/vial/select.h
  src/vial/types.c
  src/vial/types.h
  src/vial/units.c
  src/vial/value.c
  src/vial/value.h
  src/vial/vial_internal.h
  src/vial/volume.c
  src/vial/volume.h
)

# In front of every shader of md_gl. The one of WebGL2, prelude_webgl2.glsl, is for a page and not in the library
set(GL_PRELUDE_SHADER_FILES
  src/shaders/prelude_gl41.glsl
  src/shaders/gl/sphere_bounds.glsl
  src/shaders/gl/ses_patch.glsl
)

set(GL_SHADER_FILES
  src/shaders/gl/common.glsl
  src/shaders/gl/marks.glsl
  src/shaders/gl/common_vert.glsl
  src/shaders/gl/common_frag.glsl
  src/shaders/gl/polygon.glsl
  src/shaders/gl/sphere.vert
  src/shaders/gl/sphere.frag
  src/shaders/gl/stick.vert
  src/shaders/gl/stick.frag
  src/shaders/gl/circle.vert
  src/shaders/gl/circle.frag
  src/shaders/gl/slab.vert
  src/shaders/gl/slab.frag
  src/shaders/gl/ses.glsl
  src/shaders/gl/saddle.vert
  src/shaders/gl/saddle.frag
  src/shaders/gl/probe.vert
  src/shaders/gl/probe.frag
  src/shaders/gl/spline.vert
  src/shaders/gl/line.vert
  src/shaders/gl/triangle.vert
  src/shaders/gl/surface.frag
  src/shaders/gl/spline_extract.vert
  src/shaders/gl/spline_orient.vert
  src/shaders/gl/spline_subdivide.vert
  src/shaders/gl/velocity.vert
)

set(GL_GBUFFER_SHADER_FILES
  src/shaders/gl/gbuffer.glsl
)

set(GL_POST_SHADER_FILES
  src/shaders/post/quad.vert
  src/shaders/post/ao.frag
  src/shaders/post/ao_quality.frag
  src/shaders/post/compose.frag
  src/shaders/post/copy.frag
  src/shaders/post/depth_linear.frag
  src/shaders/post/depth_mip.frag
  src/shaders/post/display.frag
  src/shaders/post/dof_composite.frag
  src/shaders/post/dof_gather.frag
  src/shaders/post/dof_near.frag
  src/shaders/post/dof_near_down.frag
  src/shaders/post/dof_layer_down.frag
  src/shaders/post/dof_layer.frag
  src/shaders/post/dof_prepass.frag
  src/shaders/post/dof_tile.frag
  src/shaders/post/fxaa.frag
  src/shaders/post/luma.frag
  src/shaders/post/present.frag
  src/shaders/post/shadow.frag
  src/shaders/post/taa.frag
  src/shaders/post/upscale.frag
  src/shaders/post/velocity_neighbor_max.frag
  src/shaders/post/velocity_tile_max.frag
  src/shaders/post/visibility_blur.frag
  src/shaders/post/visibility_temporal.frag
  src/shaders/post/visibility_upsample.frag
)

set(GL_SURFACE_SHADER_FILES
  src/shaders/surface/surface_shade.glsl
  src/shaders/surface/surface_patch.glsl
  src/shaders/surface/surface_mesh.vert
  src/shaders/surface/surface_mesh.tesc
  src/shaders/surface/surface_mesh.tese
  src/shaders/surface/surface_spheres.vert
  src/shaders/surface/surface_pass.frag
  src/shaders/surface/surface_mean.frag
)

set(GL_VOLUME_SHADER_FILES
  src/shaders/volume/volume.frag
  src/shaders/volume/volume_shown.frag
  src/shaders/volume/volume_enlarge.frag
  src/shaders/volume/volume_blocks.frag
  src/shaders/volume/volume_proxy.vert
  src/shaders/volume/volume_proxy.frag
  src/shaders/volume/volume_iso.glsl
  src/shaders/volume/volume_iso.frag
  src/shaders/volume/volume_histogram.vert
  src/shaders/volume/volume_histogram.frag
  src/shaders/volume/volume_point_colors.comp
)

set(GL_RT_SHADER_FILES
  src/shaders/rt/rt_trace.frag
  src/shaders/rt/rt_filter.frag
)

set(GL_LABEL_SHADER_FILES
  src/shaders/label/label.vert
  src/shaders/label/label.frag
)

# The GTO critical point search: its kernels share one argument struct.
set(TOPO_GTO_SLANG_FILE src/shaders/topo/topo_gto_cube.slang)

# One kernel per pass for both block shapes (8x8x8, and 32x16x1 for a grid of one layer: the shape an argument,
# gto_gemm_args.slang), but the orbitals', which keep one per shape
set(GTO_SLANG_FILES
  # an orbital, per block shape, and with its normals (8x8x8)
  src/shaders/gto/eval_gto_orbital_v4.slang
  src/shaders/gto/eval_gto_orbital_v4_2d.slang
  src/shaders/gto/eval_gto_orbital_v2_normals.slang
  # the density's GEMM pass on the GEMM core (gto_gemm_core.slang)
  src/shaders/gto/eval_gto_density_core_128x32.slang
  src/shaders/gto/eval_gto_density_core_128x64.slang
  # the density's with its gradient
  src/shaders/gto/eval_gto_density_grad_core_128x32.slang
  src/shaders/gto/eval_gto_density_grad_core_128x64.slang
)
# ELF and LOL on the GEMM core: the GEMM pass (main) at either tile, and the values of its terms (finish_main: the
# tile is not its), with their entries below
set(GTO_LOC_CORE_SLANG_FILES
  src/shaders/gto/eval_gto_localization_core_128x32.slang
  src/shaders/gto/eval_gto_localization_core_128x64.slang
)

set(GEN_FILES)
set(GEN_DIR ${CMAKE_CURRENT_BINARY_DIR}/gen)
file(MAKE_DIRECTORY ${GEN_DIR})

if (MD_ENABLE_GPU)
  if (APPLE)
    set(MD_GPU_BACKEND "METAL")
    # The frameworks are linked by name, not found with find_library: a full path into the SDK makes CMake add its
    # directory as a -F search path, and headers found through -F are not system headers, so every SDK header warns
    # under -Wall -Wextra -Wpedantic. The path can also point into a different SDK than the one the compiler uses.
    # By name, the compiler and linker take them from the active SDK, as system frameworks.
    list(APPEND MD_LIBS "-framework Metal" "-framework Foundation" "-framework QuartzCore")   # QuartzCore: CAMetalLayer, for surfaces
    list(APPEND MD_CORE_FILES src/core/md_gpu_metal.m)
    set_source_files_properties(src/core/md_gpu_metal.m PROPERTIES LANGUAGE OBJC)
  else()
    include(cmake/ResolveVulkan.cmake)
    resolve_vulkan()
    set(MD_GPU_BACKEND "VULKAN")
    list(APPEND MD_LIBS vulkan_backend)
    list(APPEND MD_CORE_FILES src/core/md_gpu_vulkan.c)
  endif()

  # Backend-independent parts: errors, the memory behind md_gpu_malloc and the temp scopes, and its sub-allocator.
  list(APPEND MD_CORE_FILES src/core/md_gpu_error.c src/core/md_gpu_heap.c src/core/md_gpu_tlsf.c)
  # Long evaluations as bounded submissions, sized by their measured GPU time.
  list(APPEND MD_CORE_FILES src/core/md_gpu_pieces.c)

  include(cmake/ResolveSlang.cmake)
  resolve_slang(VERSION 2026.24.2)
  message(STATUS "mdlib: GPU backend = ${MD_GPU_BACKEND}")
  if (MD_GPU_BACKEND STREQUAL "VULKAN")
    list(APPEND MD_DEFINES MD_GPU_BACKEND_VULKAN=1)
  elseif (MD_GPU_BACKEND STREQUAL "METAL")
    list(APPEND MD_DEFINES MD_GPU_BACKEND_METAL=1)
  endif()
  list(APPEND MD_DEFINES MD_ENABLE_GPU=1)

  include(cmake/CompileGpuShaders.cmake)
endif()

if (CMAKE_C_BYTE_ORDER STREQUAL BIG_ENDIAN)
  set(MD_DEFINES ${MD_DEFINES} __BIG_ENDIAN__)
else()
  set(MD_DEFINES ${MD_DEFINES} __LITTLE_ENDIAN__)
endif()

if (${MD_ENABLE_FMA})
  set(MD_DEFINES ${MD_DEFINES} __FMA__)
endif()

if (MD_FORCE_ASSERTIONS)
  set(MD_DEFINES ${MD_DEFINES} __FORCE_ASSERTIONS__=1)
else()
  set(MD_DEFINES ${MD_DEFINES} __FORCE_ASSERTIONS__=0)    
endif()

if (MD_ENABLE_HDF5)
  # Requested, so required: a build asked for these readers fails here rather than quietly
  # producing a binary without them.
  if (WIN32)
    set(HDF5_USE_STATIC_LIBRARIES TRUE)
  endif()
  set(HDF5_PREFER_PARALLEL FALSE)
  find_package(HDF5 REQUIRED)
  list(APPEND MD_LIBS HDF5::HDF5)
  # Frames of HDF5 datasets are inflated here, outside the HDF5 lock (md_hdf5_direct.c): zlib, which HDF5 is built
  # with for its own deflate filter
  find_package(ZLIB REQUIRED)
  list(APPEND MD_LIBS ZLIB::ZLIB)

  list(APPEND MD_IO_FILES
    src/io/md_vlx.c
    src/io/md_vlx.h
    src/io/md_trexio.c
    src/io/md_trexio.h
    src/io/md_h5md.c
    src/io/md_h5md.h
    src/io/md_hdf5.c
    src/io/md_hdf5.h
    src/io/md_amber_netcdf4.c
    src/io/md_amber_netcdf4.h
    src/io/md_hdf5_direct.c
    src/io/md_hdf5_direct.h
  )
  # Relative to the executable, because md_vlx.c always prefixes the executable's own directory
  # before this value. An absolute path here - which is what this defaulted to - produced
  # "<exe_dir>/<abs_source_path>/<ident>", a path that cannot exist, so every basis lookup
  # failed and silently fell back to searching beside the data file. A consumer that sets
  # nothing should get a binary that can be moved, so that is the default; putting the basis
  # sets next to the executable is the build's job.
  if(NOT DEFINED MD_VLX_BASIS_FOLDER)
    set(MD_VLX_BASIS_FOLDER "basis")
  endif()
  list(APPEND MD_DEFINES MD_HDF5 MD_VLX_BASIS_FOLDER="${MD_VLX_BASIS_FOLDER}")
endif()

create_resources("${GL_PRELUDE_SHADER_FILES}" "${GEN_DIR}/gl_prelude.inl")
create_resources("${GL_SHADER_FILES}"         "${GEN_DIR}/gl_shaders.inl")
create_resources("${GL_GBUFFER_SHADER_FILES}" "${GEN_DIR}/gl_gbuffer_shaders.inl")
create_resources("${GL_POST_SHADER_FILES}"    "${GEN_DIR}/gl_post_shaders.inl")
create_resources("${GL_SURFACE_SHADER_FILES}" "${GEN_DIR}/gl_surface_shaders.inl")
create_resources("${GL_VOLUME_SHADER_FILES}"  "${GEN_DIR}/gl_volume_shaders.inl")
create_resources("${GL_RT_SHADER_FILES}"      "${GEN_DIR}/gl_rt_shaders.inl")
create_resources("${GL_LABEL_SHADER_FILES}"   "${GEN_DIR}/gl_label_shaders.inl")
create_resources("src/gfx/md_label_font.r8"   "${GEN_DIR}/label_font.inl")
create_resources("${CMAKE_CURRENT_SOURCE_DIR}/src/vial/prelude.vial" "${GEN_DIR}/vial_prelude.inl")

# Detect AppleClang vs other Clang
if (CMAKE_C_COMPILER_ID STREQUAL "Clang")
  if (CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")  # clang-cl
    set(COMPILER_TYPE "MSVC-Clang")
  elseif (CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "AppleClang")
    set(COMPILER_TYPE "AppleClang")
  elseif (CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")  # native Clang
    set(COMPILER_TYPE "Clang")
  else()
    set(COMPILER_TYPE "Clang-Unknown")
  endif()
elseif (CMAKE_C_COMPILER_ID STREQUAL "AppleClang")  # CMake 3.x
  set(COMPILER_TYPE "AppleClang")
elseif (CMAKE_C_COMPILER_ID STREQUAL "GNU")
  set(COMPILER_TYPE "GCC")
elseif (CMAKE_C_COMPILER_ID STREQUAL "MSVC")
  set(COMPILER_TYPE "MSVC")
else()
  set(COMPILER_TYPE "Unknown")
endif()

message(STATUS "mdlib: Compiler detected as ${COMPILER_TYPE}")

if (COMPILER_TYPE MATCHES "Clang")
  list(APPEND MD_FLAGS_EXT "-w")
  list(APPEND MD_FLAGS
    "-Wall"
    "-Wextra"
    "-Wpedantic"
    "-Wno-missing-field-initializers"
    "-Wno-missing-braces"
    "-Wno-unused-function"
    "-Wno-unused-parameter"
    "-Wno-gnu-zero-variadic-macro-arguments"
    "-Wno-nested-anon-types")

  if (COMPILER_TYPE STREQUAL "Clang") # native Clang
    list(APPEND MD_LIBS "m" "atomic")
  endif()

  if (COMPILER_TYPE STREQUAL "AppleClang")
    list(APPEND MD_FLAGS "-Wno-format")
  endif()

  # AVX/FMA flags. Every x86 CPU with AVX2 has the bit manipulation instructions of Haswell (BMI1, BMI2, LZCNT), which
  # MSVC's /arch:AVX2 assumes as well: TZCNT, BLSR and BLSI in place of BSF and its test for zero.
  if (MD_ENABLE_AVX512)
    list(APPEND MD_FLAGS_AVX "-mavx512f" "-mavx512dq" "-mbmi" "-mbmi2" "-mlzcnt")
  elseif (MD_ENABLE_AVX2)
    list(APPEND MD_FLAGS_AVX "-mavx2" "-mbmi" "-mbmi2" "-mlzcnt")
  elseif (MD_ENABLE_AVX)
    list(APPEND MD_FLAGS_AVX "-mavx")
  endif()

  if (MD_ENABLE_FMA)
    list(APPEND MD_FLAGS_AVX "-mfma")
  endif()

  # Floating point: IEEE semantics, with a multiply and an add fused into one instruction wherever the
  # target has it (arm64 always, x86 with -mfma), also across statements and the inlined SIMD wrappers.
  # The default contracts only within one expression. Math functions do not set errno.
  if (COMPILER_TYPE STREQUAL "MSVC-Clang")
    list(APPEND MD_FLAGS "/clang:-ffp-contract=fast" "/clang:-fno-math-errno")
  else()
    list(APPEND MD_FLAGS "-ffp-contract=fast" "-fno-math-errno")
  endif()

elseif (COMPILER_TYPE STREQUAL "GCC")
    list(APPEND MD_FLAGS_EXT "-w")
    list(APPEND MD_FLAGS
      "-Wall"
      "-Wextra"
      "-Wpedantic"
      "-Wno-missing-field-initializers"
      "-Wno-missing-braces"
      "-Wno-unused-function"
      "-Wno-unused-parameter"
      "-Wno-format-truncation")

    # With AVX2 the bit manipulation instructions of Haswell, as for Clang above
    if (MD_ENABLE_AVX512)
        list(APPEND MD_FLAGS_AVX "-mavx512f" "-mavx512dq" "-mbmi" "-mbmi2" "-mlzcnt")
    elseif (MD_ENABLE_AVX2)
        list(APPEND MD_FLAGS_AVX "-mavx2" "-mbmi" "-mbmi2" "-mlzcnt")
    elseif (MD_ENABLE_AVX)
        list(APPEND MD_FLAGS_AVX "-mavx")
    endif()

    if (MD_ENABLE_FMA)
        list(APPEND MD_FLAGS_AVX "-mfma")
    endif()

    # Floating point: IEEE semantics, with a multiply and an add fused wherever the target has it (as the
    # GNU dialects of C already do), math functions not setting errno, and no floating point traps to
    # preserve, which lets conditional code be vectorized. Not -ffast-math: it also assumes there are no
    # NaN or infinities, reassociates, divides by multiplying with an approximate reciprocal and drops
    # the sign of zero.
    list(APPEND MD_FLAGS "-ffp-contract=fast" "-fno-math-errno" "-fno-trapping-math")

    if (MD_LINK_STDLIB_STATIC)
      list(APPEND MD_LIBS
        "-static-libgcc"
        "-static-libstdc++")
    endif()
    find_package(Threads REQUIRED)
    list(APPEND MD_LIBS
        "m"
        "Threads::Threads")
elseif ((COMPILER_TYPE STREQUAL "MSVC"))
    # The sources are UTF-8 (VIAL's units, Å and °, in strings and in the tests): MSVC reads them as the system's code
    # page without /utf-8
    list(APPEND MD_FLAGS_EXT "/W2" "/utf-8" "/wd4305")
    list(APPEND MD_FLAGS
      "/utf-8"
      "/W4"
      "/wd4201"
      "/wd4305"
      "/wd4324"
      "/wd26451"
      "/w44255"
      "/MP"
      "/GR-"
      "/Oi"
      "/fp:precise"
      "/fp:except-")

    # A multiply and an add fused where the target has it (/arch:AVX2 and above on x64, always on ARM64),
    # with the semantics of /fp:precise otherwise. /fp:contract came with Visual Studio 2022; before it,
    # only /fp:fast contracted.
    if (MSVC_VERSION GREATER_EQUAL 1930)
        list(APPEND MD_FLAGS "/fp:contract")
    endif()

    if (MD_ENABLE_AVX512)
        list(APPEND MD_FLAGS_AVX "/arch:AVX512")
    elseif (MD_ENABLE_AVX2)
        list(APPEND MD_FLAGS_AVX "/arch:AVX2")
    elseif (MD_ENABLE_AVX)
        list(APPEND MD_FLAGS_AVX "/arch:AVX")
    endif()
      
    list(APPEND MD_DEFINES "_CRT_SECURE_NO_WARNINGS")
    
    list(APPEND MD_FLAGS_DEB "/Ob1")
    # Edit and Continue, unless the format of the debug information is chosen from the outside, as vcpkg does: /ZI would
    # override it, and move the debug information of the library to a PDB which is not installed with it
    if (NOT DEFINED CMAKE_MSVC_DEBUG_INFORMATION_FORMAT)
        list(APPEND MD_FLAGS_DEB "/ZI")
    endif()
    # Not /GL: link time code generation is for the application to choose (INTERPROCEDURAL_OPTIMIZATION in CMake), not for
    # a library to impose on what links it
    list(APPEND MD_FLAGS_REL "/GS-")
    list(APPEND MD_LINK_FLAGS_DEB "/INCREMENTAL")
    list(APPEND PROJ_FILES "mdlib.natvis")

    # The library and what links it have to agree on the runtime: where the application has chosen one, it is that
    if (NOT DEFINED CMAKE_MSVC_RUNTIME_LIBRARY)
        if (MD_LINK_STDLIB_STATIC)
            list(APPEND MD_PROPERTIES MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
        else()
            list(APPEND MD_PROPERTIES MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
        endif()
    endif()
endif()

set(MD_FLAGS ${MD_FLAGS} ${MD_FLAGS_AVX})

# Whether mdlib owns the runtime output directory. Embedded in a parent project it does not, and
# the parent is the one that places resources beside the executables.
get_directory_property(MD_HAS_PARENT PARENT_DIRECTORY)

# xdrfile of GROMACS, which the reader of xtc is tested and measured against. It is no part of the library
if (MD_UNITTEST OR MD_BENCHMARK)
  add_library(md_xdrfile STATIC EXCLUDE_FROM_ALL ext/xtc/xdrfile.c ext/xtc/xdrfile_trr.c ext/xtc/xdrfile_xtc.c)
  target_include_directories(md_xdrfile PUBLIC ext/xtc)
  target_compile_definitions(md_xdrfile PRIVATE ${MD_DEFINES})
  target_compile_options(md_xdrfile PRIVATE ${MD_FLAGS_EXT})
  if (MD_PROPERTIES)
    set_target_properties(md_xdrfile PROPERTIES ${MD_PROPERTIES})
  endif()
endif()

if (MD_UNITTEST)
  enable_testing()
  add_subdirectory(unittest)
endif()

if (MD_BENCHMARK)
  add_subdirectory(benchmark)
endif()

# The fuzzer of VIAL (unittest/fuzz_vial.c), run by hand. With clang it builds VIAL's sources on their own, instrumented,
# and takes the rest from mdlib, uninstrumented: the loaders of the test structures, the system and the units. The linker
# takes VIAL's symbols from the instrumented objects, as an archive member is only pulled in for a symbol still unresolved.
# Compilers without libFuzzer (MSVC, Apple's clang, GCC) get fuzz_vial_main.c instead.
if (MD_VIAL_FUZZ)
  find_package(Threads REQUIRED)
  add_executable(fuzz_vial unittest/fuzz_vial.c)
  target_include_directories(fuzz_vial PRIVATE src unittest ext ext/xxhash gen)
  target_compile_definitions(fuzz_vial PRIVATE MD_UNITTEST_DATA_DIR=\"${PROJECT_SOURCE_DIR}/test_data\" MD_UNITTEST_SOURCE_DIR=\"${PROJECT_SOURCE_DIR}/unittest\")
  target_link_libraries(fuzz_vial PRIVATE mdlib Threads::Threads)
  if (CMAKE_C_COMPILER_ID STREQUAL "Clang" AND NOT MSVC)
    set(VIAL_FUZZ_FILES ${MD_SCRIPT_FILES})
    list(FILTER VIAL_FUZZ_FILES INCLUDE REGEX "^src/vial/.*\\.c$")
    target_sources(fuzz_vial PRIVATE ${VIAL_FUZZ_FILES})
    add_dependencies(fuzz_vial mdlib)
    target_compile_definitions(fuzz_vial PRIVATE ${MD_DEFINES})
    target_compile_options(fuzz_vial PRIVATE ${MD_FLAGS} -g -O1 -fno-omit-frame-pointer -fsanitize=fuzzer,address,undefined -fno-sanitize-recover=undefined)
    target_link_options(fuzz_vial PRIVATE -fsanitize=fuzzer,address,undefined)
    target_link_libraries(fuzz_vial PRIVATE m)
  else()
    target_sources(fuzz_vial PRIVATE unittest/fuzz_vial_main.c)
  endif()
endif()

# The basis sets have to sit beside the executables, because MD_VLX_BASIS_FOLDER is resolved
# against the executable - the same arrangement a consuming application uses, so the tests and
# benchmarks exercise the lookup as it actually ships rather than a path that only exists in
# this source tree. md_unittest and md_benchmark share the bin directory, so one copy serves both,
# and each waits for it.
#
# Only when mdlib owns the bin directory. Embedded in a parent project, the parent copies them
# there for its own executables and makes these wait for it; copying again from here would
# declare the same output files twice.
if (MD_ENABLE_HDF5 AND NOT MD_HAS_PARENT AND (TARGET md_unittest OR TARGET md_benchmark))
  set(MD_BIN_DIR "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}")
  get_property(_is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  if (_is_multi_config)
    set(MD_BIN_DIR "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/$<CONFIG>")
  endif()
  create_copy_resource_dir_target(md_copy_basis "${CMAKE_CURRENT_SOURCE_DIR}/ext/veloxchem/basis" "${MD_BIN_DIR}/basis")
  foreach(_exe md_unittest md_benchmark)
    if (TARGET ${_exe})
      add_dependencies(${_exe} md_copy_basis)
    endif()
  endforeach()
endif()

set(SHADER_FILES ${GL_PRELUDE_SHADER_FILES} ${GL_SHADER_FILES} ${GL_GBUFFER_SHADER_FILES} ${GL_POST_SHADER_FILES} ${GL_SURFACE_SHADER_FILES} ${GL_VOLUME_SHADER_FILES} ${GL_LABEL_SHADER_FILES} ${TOPO_GTO_SLANG_FILE} ${GTO_SLANG_FILES} ${GTO_LOC_CORE_SLANG_FILES}
    src/shaders/gto/gto_gemm_core.slang src/shaders/gto/eval_gto_density_core.slang src/shaders/gto/eval_gto_density_grad_core.slang
    src/shaders/gto/eval_gto_localization_core.slang
    src/shaders/gto/gto_common.slang src/shaders/gto/gto_shell_poly.slang src/shaders/gto/gto_gemm_args.slang
    src/shaders/gto/gto_dmat_common.slang src/shaders/gto/gto_dmat.slang
    src/shaders/gto/eval_gto_density_gemm.slang
    src/shaders/gto/eval_gto_orbital.slang src/shaders/gto/gto_gradient_pack.slang
    src/shaders/gto/eval_gto_int_potential.slang src/shaders/gto/gto_int_hermite.slang
    src/shaders/gto/eval_gto_int_potential_xyz.slang src/shaders/gto/gto_int_potential_common.slang
    src/shaders/gto/eval_gto_int_potential_far.slang)

source_group("ext"      FILES ${EXT_FILES})
source_group("gen"      FILES ${GEN_FILES})
source_group("shaders"  FILES ${SHADER_FILES})
source_group("proj"     FILES ${PROJ_FILES})

set(SRC_FILES ${MD_CORE_FILES} ${MD_SYSTEM_FILES} ${MD_ANALYSIS_FILES} ${MD_QM_FILES} ${MD_IO_FILES} ${MD_GFX_FILES} ${MD_SCRIPT_FILES})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src PREFIX src FILES ${SRC_FILES})

add_library(mdlib ${SRC_FILES} ${EXT_FILES} ${GEN_FILES} ${SHADER_FILES} ${PROJ_FILES})

foreach(_dir "" system analysis qm io gfx script)
  target_include_directories(mdlib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/${_dir}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/mdlib/${_dir}>
  )
endforeach()

target_include_directories(mdlib
  PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/ext/simde>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/ext/xxhash>

  PRIVATE
  ${GEN_DIR}
)

if (MD_ENABLE_GPU)
  compile_gpu_shaders(topo_gto_cube_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/${TOPO_GTO_SLANG_FILE}
    PRECISE_MATH      # the rounding margins of the certificate assume IEEE + - * (no fast-math rewrites)
    ENTRIES   ao_main gemm_main epi_main decide_main trace_main
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gemm_core.slang
  )
  # Sources #included by the GTO kernels; slangc does not report includes.
  set(GTO_SLANG_INCLUDES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_common.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_shell_poly.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_dmat_common.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gemm_args.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_orbital.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_density_gemm.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gemm_core.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_density_core.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_density_grad_core.slang
    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_localization_core.slang
  )
  foreach(GTO_SRC ${GTO_SLANG_FILES})
    get_filename_component(GTO_STEM ${GTO_SRC} NAME_WE)
    compile_gpu_shaders(${GTO_STEM}_shaders.inl
      TARGET    mdlib
      NAMESPACE md_shader
      SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/${GTO_SRC}
      ENTRIES   main
      DEPENDS   ${GTO_SLANG_INCLUDES}
    )
  endforeach()
  # the GEMM pass at either tile; the finish once (the tile is not its)
  foreach(GTO_LOC IN ITEMS "128x32:main finish_main" "128x64:main")
    string(REPLACE ":" ";" GTO_LOC_PARTS "${GTO_LOC}")
    list(GET GTO_LOC_PARTS 0 GTO_LOC_CFG)
    list(GET GTO_LOC_PARTS 1 GTO_LOC_ENTRIES)
    separate_arguments(GTO_LOC_ENTRIES)
    compile_gpu_shaders(eval_gto_localization_core_${GTO_LOC_CFG}_shaders.inl
      TARGET    mdlib
      NAMESPACE md_shader
      SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_localization_core_${GTO_LOC_CFG}.slang
      ENTRIES   ${GTO_LOC_ENTRIES}
      DEPENDS   ${GTO_SLANG_INCLUDES}
    )
  endforeach()
  # The counting, Phi and D_b-gather passes of the two-pass (GEMM) path; Phi with gradients for ELF and LOL.
  compile_gpu_shaders(eval_gto_density_gemm_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_density_gemm.slang
    ENTRIES   count_main phi_main dgather_main phi_grad_main
    DEPENDS   ${GTO_SLANG_INCLUDES}
  )
  # md_gto_gpu_gradient_pack: normals of a gradient, packed as RGB10A2
  compile_gpu_shaders(gto_gradient_pack_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gradient_pack.slang
    ENTRIES   main
    DEPENDS   ${GTO_SLANG_INCLUDES}
  )
  # md_gto_gpu_dmat: a density matrix in tiles, built from orbitals
  compile_gpu_shaders(gto_dmat_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_dmat.slang
    ENTRIES   dmat_tiles_core
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gemm_core.slang
  )
  # md_gto_int: the potential of a Hermite charge distribution. One entry point per Hermite order,
  # so each kernel is sized for its own unrolled recursion, and the resolve pass.
  compile_gpu_shaders(eval_gto_int_potential_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_int_potential.slang
    ENTRIES   l0 l1 l2 l3 l4 l5 l6 l7 l8 resolve
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_common.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_hermite.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_potential_common.slang
  )
  # The same at arbitrary points (md_gto_int_gpu_potential_xyz_launch)
  compile_gpu_shaders(eval_gto_int_potential_xyz_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_int_potential_xyz.slang
    ENTRIES   l0 l1 l2 l3 l4 l5 l6 l7 l8 resolve
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_common.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_hermite.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_potential_common.slang
  )
  # Both, for a distribution with a far field: a group of 64 points walks the tree together
  compile_gpu_shaders(eval_gto_int_potential_far_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/eval_gto_int_potential_far.slang
    ENTRIES   xyz_bounds xyz_keys xyz_bitonic grid_lists xyz_lists
              grid_far6 grid_far7 grid_far8 grid_near0 grid_near1 grid_near2 grid_near3 grid_near4 grid_near5 grid_near6
              grid_near7 grid_near8 grid_resolve
              xyz_far6 xyz_far7 xyz_far8 xyz_near0 xyz_near1 xyz_near2 xyz_near3 xyz_near4 xyz_near5 xyz_near6
              xyz_near7 xyz_near8 xyz_resolve
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_common.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_hermite.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_int_potential_common.slang
  )
  # md_gto_iso: the gridless isosurface pipeline (md_gto_iso_gpu.inl)
  compile_gpu_shaders(gto_iso_gpu_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/iso/gto_iso_gpu.slang
    ENTRIES   iso_grid iso_scan iso_octree iso_octree_small iso_octree_size iso_octree_model iso_octree_dform iso_octree_emit iso_hash
              iso_owners iso_points iso_corners_fill iso_corners_between iso_corners_list_f1v4
              iso_gcorners_f16 iso_gcorners_f32 iso_gcorners_f64 iso_geval_f16 iso_geval_f32 iso_geval_f64
              iso_gcorners_w128 iso_gcorners_w192 iso_gcorners_y256 iso_geval_w128 iso_geval_w192 iso_geval_y256
              iso_dcorners iso_deval
              iso_flood_seed iso_flood_face iso_flood_finish iso_flood_atoms
              iso_cells iso_quads iso_relax iso_newton iso_eval_orbital iso_project_list_f1 iso_split_edges iso_split_vertices
              iso_bucket_count iso_bucket_scan iso_bucket_vertices iso_bucket_triangles
              iso_dmat_rows iso_points_load iso_points_store
              iso_comp_corners iso_comp_vertices iso_dloc_corners iso_dloc_vertices iso_comp_model
    DEPENDS   ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_gemm_core.slang
              ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto/gto_shell_poly.slang
  )
  # md_point_cloud_gpu: point clouds deposited into a field, a channel each, smoothed by each group's sigma
  # (md_point_cloud_gpu.h)
  target_sources(mdlib PRIVATE src/analysis/md_point_cloud_gpu.c src/analysis/md_point_cloud_gpu.h)
  compile_gpu_shaders(md_point_cloud_shaders.inl
    TARGET    mdlib
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/analysis/md_point_cloud.slang
    ENTRIES   pc_count pc_max pc_scale pc_deposit pc_convert pc_smooth pc_smooth_z pc_smooth_xy pc_accumulate pc_store
  )
  # md_gto.c includes one aggregate header rather than two.
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/src/shaders/gto_gpu_shaders.inl
                 ${GEN_DIR}/gto_gpu_shaders.inl COPYONLY)
  # The unit-test shaders are compiled into md_unittest (unittest/CMakeLists.txt),
  # not into the library. examples/shaders/gpu_volume.slang is not compiled at
  # all: nothing builds examples/gpu_volume.c.
endif()

if (MD_PROPERTIES)
  set_target_properties(mdlib PROPERTIES ${MD_PROPERTIES})
endif()

target_compile_definitions(mdlib PRIVATE ${MD_DEFINES})
target_compile_options(mdlib PRIVATE ${MD_FLAGS} $<$<CONFIG:Debug>:${MD_FLAGS_DEB}> $<$<CONFIG:Release>:${MD_FLAGS_REL}>)
target_link_options(mdlib PRIVATE ${MD_LINK_FLAGS} $<$<CONFIG:Debug>:${MD_LINK_FLAGS_DEB}> $<$<CONFIG:Release>:${MD_LINK_FLAGS_REL}>)
set_source_files_properties(${EXT_FILES} PROPERTIES COMPILE_OPTIONS "${MD_FLAGS_EXT}")

# The VIAL interpreter's kernels contract nothing: where a multiply and an add fuse is decided once, by the compiler, as
# an explicit fma in the IR, so the interpreter and native code give the same bits. Kernels every backend calls by
# address (com, within, the spatial search) keep mdlib's flags, since all backends share their bits.
# MSVC adds /fp:contract to MD_FLAGS and has no flag that takes it back for one file: the files say #pragma fp_contract(off).
set(VIAL_NO_CONTRACT src/vial/interp.c src/vial/kernels.c src/vial/kernels_builtins.c)
if (NOT (COMPILER_TYPE STREQUAL "MSVC"))
  if (COMPILER_TYPE STREQUAL "CLANG_CL")
    set_source_files_properties(${VIAL_NO_CONTRACT} PROPERTIES COMPILE_OPTIONS "/clang:-ffp-contract=off")
  else()
    set_source_files_properties(${VIAL_NO_CONTRACT} PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
  endif()
endif()

target_compile_features(mdlib PRIVATE c_std_11)
target_link_libraries(mdlib PUBLIC ${MD_LIBS})

# Installs mdlib as a package: find_package(mdlib CONFIG REQUIRED), then link to mdlib::mdlib.
#
# Only when mdlib is built on its own: embedded in a parent project, it would end up in what the parent installs.
# And not with the Vulkan backend, as the headers and the loader it fetches are no part of the package.
if (NOT MD_HAS_PARENT AND NOT TARGET vulkan_backend)
  set(MD_INSTALL_CMAKEDIR ${CMAKE_INSTALL_LIBDIR}/cmake/mdlib)

  install(TARGETS mdlib EXPORT mdlibTargets)
  install(EXPORT mdlibTargets NAMESPACE mdlib:: DESTINATION ${MD_INSTALL_CMAKEDIR})

  configure_file(cmake/mdlibConfig.cmake.in mdlibConfig.cmake @ONLY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/mdlibConfig.cmake DESTINATION ${MD_INSTALL_CMAKEDIR})

  # The headers in the folders they have in src/, and those of simde and xxhash, which some of them include
  install(DIRECTORY src/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mdlib
    FILES_MATCHING PATTERN "*.h" PATTERN "md_lru_cache.inl"
    PATTERN "*_internal.h" EXCLUDE
    PATTERN "shaders" EXCLUDE
    PATTERN "vial" EXCLUDE
  )
  install(DIRECTORY ext/simde/simde DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mdlib FILES_MATCHING PATTERN "*.h")
  install(FILES ext/xxhash/xxhash.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mdlib)
endif()

get_directory_property(has_parent PARENT_DIRECTORY)
if (has_parent)
    set(MD_DEFINES ${MD_DEFINES} PARENT_SCOPE)
    set(MD_FLAGS ${MD_FLAGS} PARENT_SCOPE)
    set(MD_FLAGS_DEB ${MD_FLAGS_DEB} PARENT_SCOPE)
    set(MD_FLAGS_REL ${MD_FLAGS_REL} PARENT_SCOPE)
    set(MD_FLAGS_EXT ${MD_FLAGS_EXT} PARENT_SCOPE)
    set(MD_FLAGS_AVX ${MD_FLAGS_AVX} PARENT_SCOPE)
    set(MD_LINK_FLAGS ${MD_LINK_FLAGS} PARENT_SCOPE)
    set(MD_LINK_FLAGS_DEB ${MD_LINK_FLAGS_DEB} PARENT_SCOPE)
    set(MD_LINK_FLAGS_REL ${MD_LINK_FLAGS_REL} PARENT_SCOPE)
    set(MD_ENABLE_HDF5 ${MD_ENABLE_HDF5} PARENT_SCOPE)
    set(MD_ENABLE_GPU ${MD_ENABLE_GPU} PARENT_SCOPE)
endif()
