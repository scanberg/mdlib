// md_benchmark xtc: decoding every frame of an XTC trajectory, by md_xtc (the frames read by their offsets) and by the
// reference implementation, xdrfile. MB/s is of the decoded coordinates.
//
//   md_benchmark xtc [--only mdlib|xdrfile] [file ...]

#include "bench.h"

#include <md_xtc.h>
#include <core/md_arena_allocator.h>
#include <core/md_file.h>

#include <xdrfile_xtc.h>

#include <stdio.h>

static void run_file(bench_t* b, const bench_file_t* f) {
    int num_atoms = 0;
    md_file_t file = {0};
    if (read_xtc_natoms((char*)f->path.ptr, &num_atoms) != exdrOK || num_atoms <= 0 || !md_file_open(&file, f->path, MD_FILE_READ)) {
        bench_error(b, "%s: not an XTC file", f->name);
        return;
    }
    md_allocator_i* arena = md_vm_arena_create(MD_GIGABYTES(4));
    md_array(int64_t) offsets = 0;
    md_array(double)  times = 0;
    const size_t num_frames = md_xtc_read_frame_offsets_and_times(file, &offsets, &times, arena);
    const size_t num_bytes = num_frames * (size_t)num_atoms * 3 * sizeof(float);
    float* xyz = md_vm_arena_push(arena, sizeof(float) * 3 * (size_t)num_atoms);
    printf("%s: %d atoms, %zu frames\n", f->name, num_atoms, num_frames);
    if (!num_frames) bench_error(b, "%s: no frames", f->name);

    md_array(uint8_t) data = 0;
    while (num_frames && bench_next(b, "mdlib", num_bytes)) {
        bool ok = true;
        bench_start(b);
        for (size_t i = 0; i < num_frames && ok; ++i) {
            const size_t size = (size_t)(offsets[i + 1] - offsets[i]);
            md_xtc_header_t header;
            md_array_ensure(data, size + MD_XTC_DECODE_PADDING, arena);
            ok = md_file_read_at(file, offsets[i], data, size) == size && md_xtc_decode_frame_data(data, size, &header, xyz, (size_t)num_atoms);
        }
        bench_stop(b);
        if (!ok) bench_error(b, "%s: a frame could not be decoded", f->name);
    }

    XDRFILE* xdr = xdrfile_open(f->path.ptr, "rb");
    while (num_frames && xdr && bench_next(b, "xdrfile", num_bytes)) {
        int natoms, step;
        float time, prec, box[3][3];
        bool ok = true;
        bench_start(b);
        xdr_seek(xdr, 0, SEEK_SET);
        for (size_t i = 0; i < num_frames && ok; ++i) {
            ok = read_xtc(xdr, &natoms, &step, &time, box, (rvec*)xyz, &prec) == exdrOK;
        }
        bench_stop(b);
        if (!ok) bench_error(b, "%s: a frame could not be decoded (xdrfile)", f->name);
    }
    if (xdr) xdrfile_close(xdr);
    printf("\n");
    md_file_close(&file);
    md_vm_arena_destroy(arena);
}

void bench_xtc(bench_t* b) {
    // The last three are not in test_data (too large), and are run where they have been put there
    static const char* defaults[] = { "catalyst.xtc", "amyloid-pftaa.xtc", "aspirin-phospholipase.xtc", "ef.xtc" };
    bench_opt_files(b, "", defaults, MD_COUNTOF(defaults));
    if (!bench_begin(b)) return;
    for (int i = 0; i < b->num_files; ++i) run_file(b, &b->files[i]);
}
