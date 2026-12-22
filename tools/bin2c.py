#!/usr/bin/env python3
"""
bin2c.py -- embed a binary file in a C source file.

    bin2c.py <input> <output.c> <symbol>

The output defines

    const uint32_t <symbol>_start[];
    const size_t   <symbol>_byte_size;

which compile_gpu_shaders() (cmake/CompileGpuShaders.cmake) declares in the
header it generates. md_gpu_build_shader.py imports c_source() and embeds
straight from memory; the command line is for binaries produced by another
tool, such as a .metallib.

The bytes are written as little-endian 32-bit words, not one by one: about a
third of the source text and a quarter of the initializers for the compiler to
get through, and the alignment SPIR-V needs. A binary that does not end on a
word (MSL text, a .metallib) is padded with zeros; <symbol>_byte_size is always
its own size, without the padding.

This replaces cmake/BinToC.cmake, which walked the file one byte per CMake loop
iteration and copied the whole hex string on every iteration -- quadratic, 11 s
for a 77 KB SPIR-V module against a few ms here.
"""
import struct
import sys


def c_source(data, symbol):
    """The C translation unit defining <symbol>_start and <symbol>_byte_size."""
    if not data:
        raise ValueError(f"bin2c: {symbol}: nothing to embed (empty input)")
    words = struct.unpack(f"<{(len(data) + 3) // 4}I", data + bytes(-len(data) % 4))
    rows = (",".join(map(hex, words[i:i + 8])) + ",\n" for i in range(0, len(words), 8))
    return ("#include <stdint.h>\n"
            "#include <stddef.h>\n"
            "\n"
            f"const uint32_t {symbol}_start[] = {{\n"
            + "".join(rows) +
            "};\n"
            "\n"
            f"const size_t {symbol}_byte_size = {len(data)};\n")


def main(argv):
    if len(argv) != 4:
        sys.stderr.write("usage: bin2c.py <input> <output.c> <symbol>\n")
        return 2
    with open(argv[1], "rb") as f:
        data = f.read()
    try:
        text = c_source(data, argv[3])
    except ValueError as e:
        sys.stderr.write(f"{e}\n")
        return 1
    with open(argv[2], "w", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
