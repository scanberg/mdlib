#include "ubench.h"

#include <md_gro.h>
#include <md_system.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_file.h>
#include <core/md_log.h>
#include <md_infer.h>

UBENCH_EX(gro, load) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_str_t path = MD_STR_INIT(MD_BENCHMARK_DATA_DIR "/centered.gro");

    md_file_t file = {0};
    if (!md_file_open(&file, path, MD_FILE_READ)) {
        MD_LOG_ERROR("Could not open file '%.*s'", path.len, path.ptr);
        return;
    }
    UBENCH_SET_BYTES(md_file_size(file));
    md_file_close(&file);

    // The system of the file: what loading it is
    UBENCH_DO_BENCHMARK() {
        md_arena_allocator_reset(alloc);
        md_system_t sys = { .alloc = alloc };
        md_system_state_t st = { .alloc = alloc };
        md_gro_system_init_from_file(&sys, &st, path, NULL);
    }

    md_arena_allocator_destroy(alloc);
}

UBENCH_EX(gro, postprocess) {
    md_allocator_i* alloc = md_vm_arena_create(MD_GIGABYTES(1));
    md_str_t path = MD_STR_INIT(MD_BENCHMARK_DATA_DIR "/centered.gro");

    md_system_t sys = {.alloc = alloc};
    md_system_state_t sys_state = { .alloc = alloc };
    if (!md_gro_system_init_from_file(&sys, &sys_state, path, NULL)) {
        MD_LOG_ERROR("Failed to load system for GRO postprocess benchmark\n");
        md_vm_arena_destroy(alloc);
        return;
    }

    md_system_infer(&sys, &sys_state, NULL);

    size_t reset_pos = md_vm_arena_get_pos(alloc);
    UBENCH_DO_BENCHMARK() {
        md_system_infer(&sys, &sys_state, NULL);
        md_system_reset(&sys);
        md_vm_arena_set_pos_back(alloc, reset_pos);
    }

    md_vm_arena_destroy(alloc);
}
