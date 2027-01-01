#pragma once

#include <core/md_common.h>
#include <core/md_str.h>
#include <core/md_array.h>
#include <core/md_file.h>

struct md_allocator_i;
struct md_load_desc_t;
struct md_system_t;

#ifdef __cplusplus
extern "C" {
#endif

typedef struct md_xtc_header_t {
	int32_t natoms;
	int32_t step;
	float time;
	float box[3][3];
} md_xtc_header_t;

size_t md_xtc_read_frame_offsets_and_times(md_file_t xdr_file, md_array(int64_t)* frame_offsets, md_array(double)* frame_times, struct md_allocator_i* alloc);

// Bytes past the end of a frame that the decoder may read (and never uses): a buffer holding a frame
// of frame_bytes must be readable up to frame_ptr + frame_bytes + MD_XTC_DECODE_PADDING. The decoder
// checks that it is still inside the frame after each group of atoms, not after each read, so this is
// what one group may read past the end when the frame is corrupt: 10 numbers of up to 72 bits, and its
// first number and flag, each read with an 8 byte load (110 bytes).
#define MD_XTC_DECODE_PADDING 128

// This is an internal procedure exposed to enable testing and profiling.
// Returns true if the frame was decoded into `out_header` and `out_xyz`, which has room for three floats per atom.
// The frame buffer must carry MD_XTC_DECODE_PADDING readable bytes past frame_bytes.
// Note that the data is only decoded and length units are typically nm.
bool md_xtc_decode_frame_data(const uint8_t* frame_ptr, size_t frame_bytes, md_xtc_header_t* out_header, float* out_xyz, size_t num_atoms);

// RUN
// Publishes the file as a run in the system's attribute table (see RUNS in md_system.h):
//
//     <run>/time            F64 {F}        ps
//     <run>/step            I64 {F}        the simulation step each frame was written at
//     <run>/unitcell        F32 {F,3,3}    Angstrom, the box of each frame, row i box vector i; zero
//                                          when the frame has no box
//     <run>/atom/position   F32 {F,N} c3   Angstrom, VIRTUAL: decoded from the file when a frame is
//                                          asked for, so nothing the size of the trajectory is held
//     <run>/source/path     STR            the file
//     <run>/source/offset   I64 {F}        byte offset of each frame in it
//     <run>/source/size     I64 {F}        byte size of each frame
//
// Everything but the coordinates comes from the index the trajectory keeps beside itself
// ('<file>.cache', written unless desc has MD_LOAD_FLAG_DISABLE_CACHE_WRITE), so this
// costs a scan of the headers at most and a cache read usually.
//
// The position provider reads the file through the source attributes, which is all the state it
// has, and through the io it is handed: inside an extraction context (md_system_extract_begin) the
// file stays open across frames, outside one it is opened per frame. Either way it is safe to call
// from any number of threads at once, each with its own context.
// Its user_data is sys, borrowed: the run has to be removed before the system goes, as it is when
// the prefix is removed with the trajectory. The file's atom count must match the system's.
// The atom count of the first frame, 0 when the file is not XTC
size_t md_xtc_file_atom_count(md_str_t filename);

bool md_xtc_system_publish_run(struct md_system_t* sys, md_str_t filename, md_str_t run, const struct md_load_desc_t* desc);

#ifdef __cplusplus
}
#endif
