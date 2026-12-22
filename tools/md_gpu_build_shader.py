#!/usr/bin/env python3
"""
md_gpu_build_shader.py -- build entry points of an md_gpu shader file.

compile_gpu_shaders() (cmake/CompileGpuShaders.cmake) runs this once per batch
of entry points of a file, and the one run does everything they need:

  1. Slang compiles them, for SPIR-V, and on Metal for MSL as well: in this
     process, with the library slangc itself is made of (compile_with_library).
     Starting the compiler and parsing the file cost more than compiling most
     entry points, and are paid once; slangc cannot, as it writes one SPIR-V file
     per run. Where the library does not load -- a Python of another architecture,
     a Slang without the functions used -- slangc is run for each entry point
     (compile_with_slangc): the binaries are the same.
  2. check_gpu_arg_layout.check_entry() compares the argument-struct layouts of
     the two targets; a mismatch is a build error (see that script for why).
     Vulkan builds check it too, from the SPIR-V alone.
     Every descriptor the SPIR-V declares must sit in the bindless set, where
     md_gpu's heap is (check_descriptor_sets).
  3. On Vulkan, spirv_deforward reorders the SPIR-V type section for drivers
     that reject forward-declared buffer pointers (see that script).
  4. The kernel or shader descriptor holds the group size and argument-struct
     size.
  5. With --embed, the backend's binary is written as a C array: SPIR-V on
     Vulkan, the MSL itself on Metal without an offline compiler. (With one,
     compile_gpu_shaders() builds a metallib from the MSL and embeds that.)

Why a single step: every batch becomes one build command that no other command
in the target waits on, so any generator can run them all at once -- including
MSBuild, whose parallel custom build does not order items by their inputs and
outputs.

Nothing is written unless every step succeeds for every entry point. A failed
check leaves the previous outputs older than their inputs, so the step reruns on
the next build.

Usage:
    md_gpu_build_shader.py --slangc <path> --backend VULKAN|METAL
        --namespace <ns> --gen-dir <dir> [--embed] [--bindless-space <n>]
        [--precise-math] [--debug-info] [--no-library]
        <file.slang> <entry>:compute|vertex|fragment [...]

Writes, for each entry point, into the --gen-dir:
    <stem>_<entry>.spv          SPIR-V (deforwarded on Vulkan)
    <stem>_<entry>.metal        MSL, on Metal
    <stem>_<entry>_desc.inl     the descriptor
    <ns>_<stem>_<entry>.c       the binary as a C array, with --embed
"""

import argparse
import ctypes
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

# The modules below live in the source tree; do not litter it with __pycache__.
sys.dont_write_bytecode = True
import bin2c                                    # noqa: E402
import check_gpu_arg_layout as layout           # noqa: E402
import spirv_deforward                          # noqa: E402


def slang_options(bindless_space, debug_info):
    """What every entry point is compiled with, as slangc takes it."""
    return (["-g"] if debug_info else []) + [
        # Metal reserves 'main', so Slang renames entry points.
        "-Wno-40100",
        # The bindless space is a SPIR-V notion; the Metal target in the same
        # run warns that it cannot use it. Its MSL is unaffected.
        "-Wno-39012",
        "-matrix-layout-column-major",
        "-bindless-space-index", bindless_space]


SPIRV_TARGET = ["-target", "spirv", "-emit-spirv-directly", "-profile", "glsl_450",
                # md_gpu's subgroup baseline. Declared so Slang warns (E41012) only when a
                # kernel needs more than this.
                "-capability", "subgroup_basic+subgroup_ballot+subgroup_arithmetic"]
METAL_TARGET = ["-target", "metal"]


def load_slang(slangc):
    """The library of the Slang release slangc is in, with the functions used
    here declared, or None if this Python cannot load it.

    These are the C functions of slang-deprecated.h: plain exports which take
    slangc's own options. What replaces them is C++ interfaces, which a script
    can only call by their position in a table."""
    root = Path(slangc).resolve().parent.parent
    try:
        if os.name == "nt":
            # Slang loads this one by name later, which Windows resolves to the one
            # already loaded. A search path is not honoured by every Python.
            ctypes.CDLL(str(root / "bin" / "slang-glslang.dll"))
            lib = ctypes.CDLL(str(root / "bin" / "slang.dll"))
        else:
            lib = ctypes.CDLL(str(root / "lib" / ("libslang.dylib" if sys.platform == "darwin" else "libslang.so")))
        ptr, integer = ctypes.c_void_p, ctypes.c_int
        for name, result, params in (
                ("spCreateSession", ptr, [ctypes.c_char_p]),
                ("spCreateCompileRequest", ptr, [ptr]),
                ("spProcessCommandLineArguments", integer, [ptr, ctypes.POINTER(ctypes.c_char_p), integer]),
                ("spSetTargetFlags", None, [ptr, integer, ctypes.c_uint]),
                ("spCompile", integer, [ptr]),
                ("spGetDiagnosticOutput", ctypes.c_char_p, [ptr]),
                ("spGetEntryPointCodeBlob", integer, [ptr, integer, integer, ctypes.POINTER(ptr)])):
            f = getattr(lib, name)
            f.restype, f.argtypes = result, params
        return lib
    except (OSError, AttributeError):
        return None


def blob_bytes(blob):
    """The contents of an ISlangBlob. Its functions are, in order: queryInterface,
    addRef, release, getBufferPointer, getBufferSize."""
    table = ctypes.cast(blob, ctypes.POINTER(ctypes.POINTER(ctypes.c_void_p))).contents
    data = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p)(table[3])(blob)
    size = ctypes.CFUNCTYPE(ctypes.c_size_t, ctypes.c_void_p)(table[4])(blob)
    return ctypes.string_at(data, size)


def compile_with_library(lib, source, entries, bindless_space, metal, debug_info):
    """{entry: (spirv bytes, msl bytes)} of the entry points that compile, all in
    one request."""
    args = [str(source)] + slang_options(bindless_space, debug_info) + SPIRV_TARGET
    if metal:
        args += METAL_TARGET
    for entry in entries:
        args += ["-entry", entry]
    argv = (ctypes.c_char_p * len(args))(*[a.encode("utf-8") for a in args])

    # Neither is destroyed: the process ends with the batch
    request = lib.spCreateCompileRequest(lib.spCreateSession(None))
    ok = lib.spProcessCommandLineArguments(request, argv, len(args)) >= 0
    if ok:
        # Its options have SPIR-V be one module of all the entry points. The flag for
        # that is GENERATE_WHOLE_PROGRAM; this leaves only GENERATE_SPIRV_DIRECTLY.
        lib.spSetTargetFlags(request, 0, 1 << 10)
        ok = lib.spCompile(request) >= 0
    sys.stderr.write((lib.spGetDiagnosticOutput(request) or b"").decode("utf-8", "replace"))
    if not ok:
        return {}

    def code(index, target):
        blob = ctypes.c_void_p()
        if lib.spGetEntryPointCodeBlob(request, index, target, ctypes.byref(blob)) < 0 or not blob:
            return None
        return blob_bytes(blob)

    compiled = {e: (code(i, 0), code(i, 1) if metal else None) for i, e in enumerate(entries)}
    return {e: (spv, msl) for e, (spv, msl) in compiled.items() if spv and (msl or not metal)}


def compile_with_slangc(slangc, source, entries, bindless_space, metal, debug_info):
    """The same with a slangc run for each entry point."""
    def run(cmd):
        p = subprocess.run([str(c) for c in cmd], capture_output=True, encoding="utf-8", errors="replace")
        # Pass slangc's own diagnostics through, warnings included.
        sys.stdout.write(p.stdout)
        sys.stderr.write(p.stderr)
        return p.returncode == 0

    compiled = {}
    with tempfile.TemporaryDirectory() as td:
        if len(entries) > 1 and not debug_info:
            # Parsed and checked once, as a Slang module. Not with debug information,
            # whose line numbers are to be those of the file itself.
            module = Path(td) / (source.stem + ".slang-module")
            if not run([slangc, source, "-o", module]):
                return {}
            source = module
        for entry in entries:
            spv, msl = Path(td) / "o.spv", Path(td) / "o.metal"
            cmd = [slangc, source, "-entry", entry] + slang_options(bindless_space, debug_info)
            cmd += SPIRV_TARGET + ["-o", spv]
            if metal:
                cmd += METAL_TARGET + ["-o", msl]
            if run(cmd):
                compiled[entry] = (spv.read_bytes(), msl.read_bytes() if metal else None)
    return compiled


def compile_entries(args, source, entries, metal):
    """{entry: (spirv bytes, msl bytes)}, or exit on failure; msl is None unless
    metal is set. With --debug-info: source files, lines and names for shader
    profilers (SPIR-V: NonSemantic.Shader.DebugInfo.100)."""
    lib = None if args.no_library else load_slang(args.slangc)
    if lib:
        compiled = compile_with_library(lib, source, entries, args.bindless_space, metal, args.debug_info)
    else:
        compiled = compile_with_slangc(args.slangc, source, entries, args.bindless_space, metal, args.debug_info)
    failed = [e for e in entries if e not in compiled]
    if failed:
        sys.stderr.write(f"Slang failed for {source}: {' '.join(failed)}\n")
        sys.exit(1)
    return compiled


def check_descriptor_sets(spv, bindless_space):
    """The DescriptorSet of every descriptor in the SPIR-V, if one is not the
    bindless space -- a problem md_gpu would otherwise only meet at pipeline
    creation (the heap missing from the layout). Slang moves its heap off the
    requested space when the file declares [vk::constant_id] constants (it
    warns E39012, which the build silences for the Metal target's sake), so
    that is what the message points at."""
    words = struct.unpack("<%dI" % (len(spv) // 4), spv)
    sets = set()
    i = 5
    while i < len(words):
        op, n = words[i] & 0xFFFF, words[i] >> 16
        if n == 0:
            break
        if op == 71 and n >= 4 and words[i + 2] == 34:      # OpDecorate <id> DescriptorSet <set>
            sets.add(words[i + 3])
        i += n
    wrong = sorted(x for x in sets if x != int(bindless_space))
    if not wrong:
        return None
    return (f"descriptors in set {', '.join(map(str, wrong))}, not the bindless set {bindless_space}; "
            "declare specialization constants with [SpecializationConstant], not [vk::constant_id] "
            "(which moves Slang's bindless heap)")


def write_atomic(path, data):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def build_entry(args, src, entry, stage, spv, msl):
    """The files of one compiled entry point: [(path, bytes)], or None if a check
    rejects it."""
    problems, group_size, args_size = layout.check_entry(
        src.name, entry, stage != "compute", spv, msl.decode("utf8", "replace") if msl is not None else None)
    if problems:
        layout.report(problems)
        return None
    problem = check_descriptor_sets(spv, args.bindless_space)
    if problem:
        sys.stderr.write(f"{src.name}:{entry}: {problem}\n")
        return None

    if args.backend == "VULKAN":
        try:
            words = struct.unpack("<%dI" % (len(spv) // 4), spv)
            out, _, _ = spirv_deforward.deforward(words)
        except ValueError as e:
            sys.stderr.write(f"{src.name}:{entry}: {e}\n")
            return None
        spv = struct.pack("<%dI" % len(out), *out)

    # Must match the names and the symbol of compile_gpu_shaders().
    gen, stem = Path(args.gen_dir), f"{src.stem}_{entry}"
    symbol = f"{args.namespace}_{stem}"
    outputs = [
        (gen / f"{stem}.spv", spv),
        (gen / f"{stem}_desc.inl", layout.descriptor_source(
            args.namespace, src.stem, entry, group_size, args_size,
            f"tools/md_gpu_build_shader.py from {src.name} [{entry}]",
            args.precise_math).encode()),
    ]
    if msl is not None:
        outputs.append((gen / f"{stem}.metal", msl))
    if args.embed:
        blob = spv if args.backend == "VULKAN" else msl
        outputs.append((gen / f"{symbol}.c", bin2c.c_source(blob, symbol).encode()))
    return outputs


def main():
    ap = argparse.ArgumentParser(description="Build entry points of an md_gpu shader file.")
    ap.add_argument("--slangc", required=True)
    ap.add_argument("--no-library", action="store_true", help="run slangc even where its library loads")
    ap.add_argument("--bindless-space", default="0")
    ap.add_argument("--backend", required=True, choices=["VULKAN", "METAL"])
    ap.add_argument("--namespace", required=True)
    ap.add_argument("--gen-dir", required=True, help="where the outputs go")
    ap.add_argument("--embed", action="store_true", help="write the backend binary as a C array too")
    ap.add_argument("--precise-math", action="store_true",
                    help="the descriptor asks for IEEE floating point (Metal: no fast math)")
    ap.add_argument("--debug-info", action="store_true",
                    help="compile with debug information (slangc -g), for shader profilers")
    ap.add_argument("source")
    ap.add_argument("entries", nargs="+", metavar="entry:stage")
    args = ap.parse_args()

    src, stages = Path(args.source), {}
    for spec in args.entries:
        entry, _, stage = spec.partition(":")
        if stage not in ("compute", "vertex", "fragment"):
            ap.error(f"{spec}: expected <entry>:compute, :vertex or :fragment")
        stages[entry] = stage

    compiled = compile_entries(args, src, list(stages), args.backend == "METAL")
    built = [build_entry(args, src, entry, stage, *compiled[entry]) for entry, stage in stages.items()]
    if None in built:
        return 1
    for path, data in (f for files in built for f in files):
        write_atomic(path, data)
    return 0


if __name__ == "__main__":
    sys.exit(main())
