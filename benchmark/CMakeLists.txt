project(md_benchmark LANGUAGES C)

# bench_rev.h: the mdlib commit the benchmarks are built from ("branch@hash", plus any locally changed files),
# which each prints in its header, so every result says which source produced it (see bench_version.cmake).
# A target, so that it runs on every build: at configure time it would go stale on a checkout, a commit or an edit,
# none of which reconfigures, and a custom command reruns only when its listed DEPENDS change, which git state has
# none of. The header is rewritten only when the text changes, so an unchanged checkout rebuilds nothing.
add_custom_target(md_bench_rev
    COMMAND ${CMAKE_COMMAND} -DSRC=${CMAKE_CURRENT_SOURCE_DIR}/.. -DOUT=${CMAKE_CURRENT_BINARY_DIR}/bench_rev.h
            -P ${CMAKE_CURRENT_SOURCE_DIR}/bench_version.cmake
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/bench_rev.h
    VERBATIM)

# Every benchmark is a function of the one executable: md_benchmark <name> [options] (benchmark.c lists them, bench.h is
# what they are written with). What a build lacks (HDF5, the GPU) a benchmark finds out itself.
add_executable(md_benchmark
    benchmark.c
    bench.c
    bench.h
    bench_qm.c
    bench_qm.h
    bench_allocator.c
    bench_coords.c
    bench_esp.c
    bench_gto.c
    bench_infer.c
    bench_iso.c
    bench_load.c
    bench_parse.c
    bench_point_cloud.c
    bench_spatial.c
    bench_topo.c
    bench_vial.c
    bench_xtc.c
)

get_filename_component(MD_BENCHMARK_DATA_DIR ../test_data ABSOLUTE)
target_compile_definitions(md_benchmark PRIVATE MD_BENCHMARK_DATA_DIR=\"${MD_BENCHMARK_DATA_DIR}\" ${MD_DEFINES})
target_compile_options(md_benchmark PRIVATE ${MD_FLAGS} $<$<CONFIG:Debug>:${MD_FLAGS_DEB}> $<$<CONFIG:Release>:${MD_FLAGS_REL}>)
target_link_options(md_benchmark PRIVATE ${MD_LINK_FLAGS} $<$<CONFIG:Debug>:${MD_LINK_FLAGS_DEB}> $<$<CONFIG:Release>:${MD_LINK_FLAGS_REL}>)
target_link_libraries(md_benchmark PRIVATE mdlib $<$<PLATFORM_ID:Windows>:psapi>)
target_include_directories(md_benchmark PRIVATE ${CMAKE_CURRENT_BINARY_DIR} ../ext/xtc/)
add_dependencies(md_benchmark md_bench_rev)

if (MD_ENABLE_GPU)
  compile_gpu_shaders(bench_point_cloud_shaders.inl
    TARGET    md_benchmark
    NAMESPACE md_shader
    SOURCE    ${CMAKE_CURRENT_SOURCE_DIR}/shaders/bench_point_cloud.slang
    ENTRIES   pc_count pc_max pc_scale pc_deposit pc_convert pc_smooth pc_smooth_z pc_smooth_xy
  )
endif()
