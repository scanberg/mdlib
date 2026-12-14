#!/usr/bin/env python3
"""
check_gpu_arg_layout.py -- portability check for md_gpu argument structs.

Why this exists
---------------
An md_gpu kernel takes one pointer to a caller-defined argument struct, and the
host mirrors that struct in C. A single C mirror has to be correct for *both*
backends, so the struct must lay out identically in SPIR-V and in Metal Shading
Language. Slang emits SPIR-V with scalar layout -- a vector's alignment is its
component's, and uint3 occupies 12 bytes -- while MSL gives uint2 8/8, uint3
16/16 and uint4 16/16. So:

    struct { uint n; uint4 v; ... }
        SPIR-V: n@0  v@4
        MSL:    n@0  v@16

and the one C struct the host fills is wrong on one backend -- silently, with no
diagnostic from either toolchain.

md_gpu.h answers this with an ABI rule rather than with per-backend types. The
vector *sizes* already agree, so the two layouts agree exactly when every vector
member sits at an offset satisfying the stricter (Metal) alignment:

    vec2, texture/sampler handle    offset must be a multiple of 8
    vec4, float4x4                  offset must be a multiple of 16

(Scalars and 8-byte device pointers place themselves.)

Three-component vectors are not allowed at all. Their sizes differ -- 12 bytes
against 16 -- and no padding reconciles that, because MSL's slack sits *inside*
the vector while SPIR-V's sits after it, so every following member shifts by 4
on one target only. Landing one on a 16-byte boundary fixes where it starts and
nothing else. Use a 4-vector with an unused .w, or scalars.

This script is what makes that a rule rather than a convention. For each entry
point it takes the shader as compiled for both targets and rejects an argument
struct if

  1. it contains a 3-component vector, or
  2. the SPIR-V and MSL layouts disagree at any member, or
  3. it is indexed as an array (a table of records) and its stride in SPIR-V
     is not its size in MSL. With a 4-vector in it, the struct is rounded up to
     8 bytes in SPIR-V (its pointers' alignment) and to 16 in MSL and in C: its
     members agree and every record after the first is still read askew. Pad
     the struct's end, in the shader and in the mirror.

Whatever passes can be mirrored by one C struct built from md_gpu.h's
md_gpu_uint4 / md_gpu_float4x4 / ... -- which carry the required alignment and
no #ifdef, so the header does not need to know which backend it was built for.

  * SPIR-V offsets come from OpMemberDecorate Offset in the compiled module.
  * Metal offsets are computed from Slang's generated MSL.

The measured SPIR-V is also compared against the model, so a future Slang that
changes its layout rules is caught here rather than in a wrong result several
launches downstream.

Kernel descriptors
------------------
descriptor_source() turns what the check reads out of the compiled shader into
a ready descriptor for the entry point:

    static inline md_gpu_kernel_desc_t <ns>_<stem>_<entry>_kernel(void);
    static inline md_gpu_shader_t      <ns>_<stem>_<entry>_shader(void);

filled with the embedded code, the group size read from the SPIR-V
(OpExecutionMode LocalSize) and the argument-struct size from the same layout
model the check uses -- so no call site ever repeats [numthreads] or sizeof by
hand, and md_gpu can reject a launch whose argument block has the wrong size.

Usage
-----
The build does not run this script: tools/md_gpu_build_shader.py compiles each
entry point once, for both targets in one slangc run, and calls check_entry()
and descriptor_source() on the result. Run on its own, the script checks the
entry points of a file without building anything:

    python3 tools/check_gpu_arg_layout.py --slangc <path> <file.slang> <entry>...
        [--vertex <entry>...] [--fragment <entry>...]
"""

import argparse
import re
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

STRUCT_RE = re.compile(r'^struct\s+(\w+)\s*\{(.*?)^\};', re.M | re.S)

# Metal Shading Language: scalars natural; vec2 8/8; vec3 and vec4 16/16;
# device/constant pointers 8/8; texture and sampler handles 8/8.
MSL_TYPES = {
    'bool': (1, 1), 'char': (1, 1), 'uchar': (1, 1),
    'short': (2, 2), 'ushort': (2, 2), 'half': (2, 2),
    'int': (4, 4), 'uint': (4, 4), 'float': (4, 4),
    'long': (8, 8), 'ulong': (8, 8),
    'int2': (8, 8), 'uint2': (8, 8), 'float2': (8, 8),
    'int3': (16, 16), 'uint3': (16, 16), 'float3': (16, 16),
    'int4': (16, 16), 'uint4': (16, 16), 'float4': (16, 16),
    'half2': (4, 4), 'half3': (8, 8), 'half4': (8, 8),
    # Slang lowers a float4x4 to a wrapper holding array<float4,4>: four
    # 16-byte columns. Measured, not assumed.
    '_MatrixStorage_float4x4': (64, 16),
    # A device pointer and a bindless texture/sampler handle are both plain
    # 8-byte, 8-aligned values here.
    'ptr': (8, 8), 'handle': (8, 8),
}


def run_slang(slangc, source, entry, target, extra, suffix):
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / ("o" + suffix)
        cmd = [slangc, str(source), "-target", target, "-entry", entry,
               "-Wno-40100", "-o", str(out)] + extra
        p = subprocess.run(cmd, capture_output=True, text=True)
        if not out.exists():
            raise SystemExit(f"slangc failed for {source}:{entry} [{target}]\n{p.stderr}")
        return out.read_bytes()


def spirv_struct_offsets(blob):
    """{struct name: [(field, offset), ...]} from OpMemberDecorate Offset."""
    words = struct.unpack('<%dI' % (len(blob) // 4), blob)
    i, ins = 5, []
    while i < len(words):
        op, count = words[i] & 0xFFFF, words[i] >> 16
        if count == 0:
            break
        ins.append((op, list(words[i:i + count])))
        i += count

    def text(ws):
        return b''.join(struct.pack('<I', v) for v in ws).split(b'\0')[0].decode('utf8', 'replace')

    names, members, offsets = {}, {}, {}
    for op, x in ins:
        if op == 5:                                  # OpName
            names[x[1]] = text(x[2:])
        elif op == 6:                                # OpMemberName
            members.setdefault(x[1], {})[x[2]] = text(x[3:])
        elif op == 72 and x[3] == 35:                # OpMemberDecorate Offset
            offsets.setdefault(x[1], {})[x[2]] = x[4]

    out = {}
    for sid, offs in offsets.items():
        name = names.get(sid)
        if not name:
            continue
        out[base_name(name)] = [(members.get(sid, {}).get(k, f'm{k}'), offs[k]) for k in sorted(offs)]
    return out


def spirv_indexed_strides(blob):
    """{struct name: {ArrayStride, ...}} of the structs a pointer is indexed
    over (OpPtrAccessChain: p[i], p + i), as the module steps from one to the
    next. A struct only ever reached as *p has no stride that matters."""
    words = struct.unpack('<%dI' % (len(blob) // 4), blob)
    i, names, pointee, stride, typed, bases = 5, {}, {}, {}, {}, set()
    while i < len(words):
        op, count = words[i] & 0xFFFF, words[i] >> 16
        if count == 0:
            break
        x = words[i:i + count]
        if op == 5:                                  # OpName
            names[x[1]] = b''.join(struct.pack('<I', v) for v in x[2:]).split(b'\0')[0].decode('utf8', 'replace')
        elif op == 32:                               # OpTypePointer
            pointee[x[1]] = x[3]
        elif op == 71 and x[2] == 6:                 # OpDecorate ArrayStride
            stride[x[1]] = x[3]
        elif op not in (6, 39, 71, 72) and count >= 3 and x[1] in pointee:
            typed[x[2]] = x[1]                       # a value of a pointer type: its result type first
        if op in (67, 70):                           # OpPtrAccessChain, OpInBoundsPtrAccessChain
            bases.add(x[3])
        i += count

    out = {}
    for b in bases:
        t = typed.get(b)
        name = names.get(pointee.get(t))
        if name and t in stride:
            out.setdefault(base_name(name), set()).add(stride[t])
    return out


def msl_structs(text):
    return dict(STRUCT_RE.findall(text))


def msl_arg_struct_names(structs):
    """Pointee types of the Root struct's members -- the argument structs."""
    names = set()
    for _, body in structs.items():
        for m in re.finditer(r'^\s*(\w+)\s+(?:device|constant)\s*\*\s*\w+\s*;', body, re.M):
            names.add(m.group(1))
    return names


ENTRY_BUF_RE = re.compile(r'(\w+)\s+constant\s*\*\s*(\w+)\s*\[\[buffer\(\d+\)\]\]')


def msl_root_arg_struct(text, structs):
    """The argument struct proper: the block itself where the entry point takes
    it as md_args_ub (`Args constant* md_args_ub_N [[buffer(N)]]`, MD_ARGS),
    else the pointee of the root struct it takes as `Root constant* x
    [[buffer(N)]]`. None if not found."""
    params = ENTRY_BUF_RE.findall(text)
    for ty, name in params:
        if name.startswith('md_args_ub') and ty in structs:
            return ty
    for ty, name in params:
        if ty in structs:
            p = re.search(r'^\s*(\w+)\s+(?:device|constant)\s*\*\s*\w+\s*;', structs[ty], re.M)
            if p:
                return p.group(1)
    return None


def msl_root_struct(text):
    """The root's type (a pointer to the argument struct), where the entry point takes one"""
    for ty, name in ENTRY_BUF_RE.findall(text):
        if not name.startswith('md_args_ub'):
            return ty
    return None


def base_name(name):
    """Normalise a struct name to compare across targets.

    Slang decorates the SPIR-V type with the layout it chose ('RootArgs_natural',
    'FillRoot_std430') and the MSL type with a disambiguating index
    ('RootArgs_natural_0'), so the suffixes can stack. Strip until stable."""
    prev = None
    while prev != name:
        prev = name
        name = re.sub(r'_(natural|std430|std140|scalar|packed)$', '', name)
        name = re.sub(r'_\d+$', '', name)
    return name


def normalise_member_type(base):
    """Map Slang's generated matrix-storage wrapper onto a modelled type."""
    if base.startswith('_MatrixStorage_float4x4'):
        return '_MatrixStorage_float4x4'
    return base


# SPIR-V as Slang emits it for a pointer-accessed struct: scalar layout, so a
# vector's alignment is its component's and a 3-vector is not rounded up. The
# 3-vector rows exist so a violation can be reported precisely, not because a
# 3-vector is ever allowed to pass.
SCALAR_TYPES = {
    'bool': (1, 1), 'char': (1, 1), 'uchar': (1, 1),
    'short': (2, 2), 'ushort': (2, 2), 'half': (2, 2),
    'int': (4, 4), 'uint': (4, 4), 'float': (4, 4),
    'long': (8, 8), 'ulong': (8, 8),
    'int2': (8, 4), 'uint2': (8, 4), 'float2': (8, 4),
    'int3': (12, 4), 'uint3': (12, 4), 'float3': (12, 4),
    'int4': (16, 4), 'uint4': (16, 4), 'float4': (16, 4),
    'half2': (4, 2), 'half3': (6, 2), 'half4': (8, 2),
    # Same 64 bytes in SPIR-V, but scalar layout aligns it to its component.
    # So a float4x4 agrees across targets exactly when it sits on a 16-byte
    # offset -- being the first member is the usual way that happens.
    '_MatrixStorage_float4x4': (64, 4),
    # A device pointer is a 64-bit PhysicalStorageBuffer address: 8/8. A
    # bindless handle is NOT -- Slang lowers DescriptorHandle<T> to a pair of
    # 32-bit words, so scalar layout gives it 8/4 where MSL gives 8/8. Like a
    # vec2, it agrees across the targets only on an 8-byte boundary.
    'ptr': (8, 8), 'handle': (8, 4),
}


# Types whose *size* differs between the targets (12 bytes in SPIR-V, 16 in
# MSL). Nothing the surrounding struct can do reconciles that, so they are
# rejected outright rather than modelled.
VEC3_TYPES = {'int3', 'uint3', 'float3', 'half3'}


def msl_fields(body, known=None):
    """[(field, msl_type_name), ...] or None if a member is not understood.
    `known`: the types modelled (MSL_TYPES and the structs nested_tables found)."""
    known = MSL_TYPES if known is None else known
    out = []
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith('//'):
            continue
        m = re.match(r'(?:const\s+)?(\w+)(?:<[^>]*>)?\s+(?:device|constant|thread)\s*\*\s*(\w+)\s*;', line)
        if m:
            out.append((m.group(2), '*'))
            continue
        m = re.match(r'(\w+)(<[^>]*>)?\s+(\w+)\s*;', line)
        if not m:
            continue
        base, field = normalise_member_type(m.group(1)), m.group(3)
        if base in known or base.startswith('texture') or base == 'sampler':
            out.append((field, base))
        else:
            return None
    return out


def plain(name):
    """Strip the disambiguating suffix Slang appends to MSL field names."""
    return re.sub(r'_\d+$', '', name)


def kind(ty):
    """Collapse a member's spelling onto a row in the layout tables."""
    if ty == '*':
        return 'ptr'
    if ty.startswith('texture') or ty == 'sampler':
        return 'handle'
    return ty


def spirv_local_size(blob):
    """(x, y, z) from OpExecutionMode LocalSize, or None."""
    words = struct.unpack('<%dI' % (len(blob) // 4), blob)
    i = 5
    while i < len(words):
        op, count = words[i] & 0xFFFF, words[i] >> 16
        if count == 0:
            break
        if op == 16 and count >= 6 and words[i + 2] == 17:
            return tuple(words[i + 3:i + 6])
        i += count
    return None


def model_size(fields, table):
    """sizeof the struct under `table`'s rules: end of the last member, rounded
    up to the largest member alignment -- which is what C does for the mirror
    built from md_gpu.h's types."""
    off, max_align = 0, 1
    for _, ty in fields:
        size, align = table[kind(ty)]
        off = (off + align - 1) // align * align + size
        max_align = max(max_align, align)
    return (off + max_align - 1) // max_align * max_align


def nested_tables(structs):
    """MSL_TYPES and SCALAR_TYPES with the structs of the MSL whose members
    are understood added as types of their own (size, alignment), those
    nested in them first: an argument struct may hold one by value (md_render's
    Args its ViewData). The SPIR-V's alignment of a struct is its members'
    largest under scalar layout, the MSL's under MSL's; its size the model's."""
    msl_t, sca_t = dict(MSL_TYPES), dict(SCALAR_TYPES)
    changed = True
    while changed:
        changed = False
        for name, body in structs.items():
            if name in msl_t:
                continue
            fields = msl_fields(body, msl_t)
            if not fields:
                continue
            msl_t[name] = (model_size(fields, msl_t), max(msl_t[kind(t)][1] for _, t in fields))
            sca_t[name] = (model_size(fields, sca_t), max(sca_t[kind(t)][1] for _, t in fields))
            changed = True
    return msl_t, sca_t


def model_offsets(fields, table):
    off, out = 0, []
    for field, ty in fields:
        size, align = table[kind(ty)]
        off = (off + align - 1) // align * align
        out.append((field, off))
        off += size
    return out


def check_entry(src_name, entry, raster, spv, msl):
    """Check the argument structs of one entry point.

    `spv` is the SPIR-V module and `msl` the MSL source that slangc produced
    for the entry point; `raster` is true for a vertex or fragment stage.

    Returns (problems, group_size, args_size). group_size is the LocalSize
    (x, y, z), None for a raster stage; args_size is the size of the argument
    struct the stage receives, 0 if it takes none.
    """
    problems, checked, args_size = [], 0, 0
    spv_layout = spirv_struct_offsets(spv)
    structs    = msl_structs(msl)
    msl_t, sca_t = nested_tables(structs)
    targets    = msl_arg_struct_names(structs)
    local      = None if raster else spirv_local_size(spv)
    if not raster and local is None:
        return [f"{src_name}:{entry}: no LocalSize in the SPIR-V; is [numthreads] missing?"], None, 0
    root_args = msl_root_arg_struct(msl, structs)
    if root_args:
        targets.add(root_args)              # the block itself, where no struct points at it (md_args_ub)
    root_struct = msl_root_struct(msl)
    if not targets:
        if not raster:            # a vertex or fragment stage may take no arguments
            problems.append(f"{src_name}:{entry}: no argument struct found in the generated MSL")
        return problems, local, 0

    for mname in sorted(targets):
        body = structs.get(mname)
        if body is None:
            continue
        base   = base_name(mname)
        fields = msl_fields(body, msl_t)
        s_off  = spv_layout.get(base)
        if fields is None:
            problems.append(f"{src_name}:{entry}: {base} has a member type this check does "
                            f"not model; verify its layout by hand")
            continue
        if s_off is None and (mname == root_struct or base == 'MdGpuRoot'):
            # the root, a pointer to the argument struct: on Vulkan MD_ARGS reads the struct's uniform buffer
            # (md_gpu.slang), and an entry point that does not write through the root has none in its SPIR-V
            continue
        if s_off is None:
            problems.append(f"{src_name}:{entry}: {base} has no SPIR-V member offsets "
                            f"(is it used by this entry point?)")
            continue
        checked += 1

        # Rule 1: no 3-component vectors. Report every offender rather
        # than the first, since the fix is the same for all of them and the
        # author would otherwise rebuild once per member.
        bad3 = [f for f, ty in fields if ty in VEC3_TYPES]
        if bad3:
            for f in bad3:
                problems.append(
                    f"{src_name}:{entry}: {base}.{plain(f)} is a 3-component vector, which is "
                    f"12 bytes in SPIR-V and 16 in MSL. No padding fixes this -- use a "
                    f"4-vector with an unused .w, or separate scalars.")
            continue

        # SPIR-V is measured from the module; Metal is modelled from the MSL
        # layout rules, because there is no Metal compiler here. Check the
        # model against the measurement first: if the two disagree, Slang has
        # changed its layout and every conclusion below is worthless.
        spv_model = model_offsets(fields, sca_t)
        msl_model = model_offsets(fields, msl_t)
        if mname == root_args:
            args_size = model_size(fields, msl_t)

        if len(s_off) != len(spv_model):
            problems.append(f"{src_name}:{entry}: {base}: SPIR-V reports {len(s_off)} members, "
                            f"the model expects {len(spv_model)}")
            continue
        stale = False
        for (n1, o1), (_, o2) in zip(s_off, spv_model):
            if o1 != o2:
                problems.append(
                    f"{src_name}:{entry}: {base}.{n1} is at offset {o1} in SPIR-V but this "
                    f"script's model of scalar layout says {o2}. Slang's layout rules have "
                    f"changed; SCALAR_TYPES here (and the ABI rule in md_gpu.h) need "
                    f"revisiting before anything else in this report is trustworthy.")
                stale = True
                break
        if stale:
            continue

        # Rule 2: the two targets must agree member for member. Under the
        # ABI rule they can, and where they do not it is always the same
        # cause -- a vector sitting at an offset that does not satisfy its
        # Metal alignment -- so say what to pad and by how much.
        for (n1, o1), (_, o2) in zip(spv_model, msl_model):
            if o1 != o2:
                need = msl_t.get(kind(dict(fields).get(n1, '')), (0, 0))[1]
                hint = (f" Pad the members before it so {plain(n1)} starts on a "
                        f"{need}-byte boundary." if need else "")
                problems.append(
                    f"{src_name}:{entry}: {base}.{plain(n1)} lands at offset {o1} in "
                    f"SPIR-V but {o2} in MSL, so one C mirror cannot be right for "
                    f"both.{hint} (offsets in {base}: "
                    f"SPIR-V {[o for _, o in spv_model]}, MSL {[o for _, o in msl_model]})")
                break

    # Rule 3: a table's records must be as far apart on both targets. The
    # stride is measured from the module, the MSL's size modelled; a struct
    # whose members the model does not understand is left to rule 2's report.
    sizes = {base_name(n): msl_t[n][0] for n in structs if n in msl_t}
    for base, strides in sorted(spirv_indexed_strides(spv).items()):
        for stride in sorted(strides):
            if base in sizes and stride != sizes[base]:
                problems.append(
                    f"{src_name}:{entry}: {base} is indexed as an array with a stride of {stride} "
                    f"bytes in SPIR-V but is {sizes[base]} in MSL and C, so every record after the "
                    f"first is read from the wrong place. Pad its end with {(sizes[base] - stride) // 4} "
                    f"uint, in the shader and in the C mirror.")

    if not raster and checked == 0 and not problems:
        problems.append(f"{src_name}:{entry}: no argument structs found to check")
    return problems, local, args_size


def report(problems, out=sys.stderr):
    print("md_gpu argument structs are not portable across backends:\n", file=out)
    for p in sorted(set(problems)):
        print("  " + p, file=out)


def descriptor_source(ns, stem, entry, group_size, args_size, origin, precise_math=False):
    """C source of the descriptor function for one entry point. `group_size`
    is None for a vertex or fragment stage. `origin` names the generator in
    the do-not-edit banner. `precise_math`: the descriptor asks for IEEE
    floating point (Metal: no fast math)."""
    sym = f"{ns}_{stem}_{entry}"
    lines = [
        f"/* Generated by {origin} -- do not edit. */",
        "#pragma once",
        "#include <core/md_gpu.h>",
        "",
    ]
    if group_size is None:
        lines += [
            f"/* vertex / fragment stage, argument struct {args_size} bytes"
            + (" (none)" if args_size == 0 else "") + " */",
            f"static inline md_gpu_shader_t {sym}_shader(void) {{",
            f"    md_gpu_shader_t d = {{0}};",
            f"    d.code      = {sym}_start;",
            f"    d.code_size = {sym}_byte_size;",
            f"    d.args_size = {args_size};",
        ] + ([f"    d.precise_math = true;"] if precise_math else []) + [
            f"    return d;",
            f"}}",
            "",
        ]
    else:
        gx, gy, gz = group_size
        lines += [
            f"/* [numthreads({gx}, {gy}, {gz})], argument struct {args_size} bytes"
            + (" (unchecked)" if args_size == 0 else "") + " */",
            f"static inline md_gpu_kernel_desc_t {sym}_kernel(void) {{",
            f"    md_gpu_kernel_desc_t d = {{0}};",
            f"    d.code          = {sym}_start;",
            f"    d.code_size     = {sym}_byte_size;",
            f"    d.label         = \"{stem}.{entry}\";",
            f"    d.group_size[0] = {gx};",
            f"    d.group_size[1] = {gy};",
            f"    d.group_size[2] = {gz};",
            f"    d.args_size     = {args_size};",
        ] + ([f"    d.precise_math  = true;"] if precise_math else []) + [
            f"    return d;",
            f"}}",
            "",
        ]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(
        description="Check that the md_gpu argument structs of a .slang file lay out "
                    "identically in SPIR-V and MSL.")
    ap.add_argument("--slangc", required=True)
    ap.add_argument("--bindless-space", default="0")
    ap.add_argument("source")
    ap.add_argument("entries", nargs="*", help="compute entry points (kernels)")
    ap.add_argument("--vertex", nargs="*", default=[], help="vertex entry points")
    ap.add_argument("--fragment", nargs="*", default=[], help="fragment entry points")
    args = ap.parse_args()

    src = Path(args.source)
    raster = set(args.vertex) | set(args.fragment)
    all_entries = list(args.entries) + list(args.vertex) + list(args.fragment)
    if not all_entries:
        print(f"{src.name}: no entry points given", file=sys.stderr)
        return 1

    problems = []
    for entry in all_entries:
        spv = run_slang(args.slangc, src, entry, "spirv",
                        ["-emit-spirv-directly", "-profile", "glsl_450",
                         "-bindless-space-index", args.bindless_space], ".spv")
        msl = run_slang(args.slangc, src, entry, "metal", [], ".metal").decode('utf8', 'replace')
        problems += check_entry(src.name, entry, entry in raster, spv, msl)[0]

    if problems:
        report(problems)
        return 1
    print(f"md_gpu arg layout OK: {src.name} ({len(all_entries)} entry points)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
