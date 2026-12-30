#!/usr/bin/env python3
"""Renames the short names kept in place in C and C++ sources, as mdlib renamed them.

    md_label_t, md_label_make, MD_LABEL, ...     -> md_name8_t, md_name8_make, MD_NAME8, ...
    md_label16_t, md_label16_make, ...           -> md_name16_t, md_name16_make, ...
    core/md_label.h                              -> core/md_name.h

md_label_t is now a text at a point of a scene (gfx/md_label.h). So run this over a branch made before the rename, and
merge or rebase it after, not the other way around:

    python3 tools/rename_label_type.py <file or directory>...            rewrite the files in place
    python3 tools/rename_label_type.py --dry-run <file or directory>...  list what would change

Files which use the labels of a scene are left alone and reported. Comments are rewritten where they name the type, and
else are not. The header itself is to be moved with git mv.

Two functions changed besides, whose calls are reported and are to be changed by hand:

    md_system_infer_particle_types_from_labels(sys, labels, ex)
        -> md_system_infer_particle_types(sys, md_name8_source(names, count), ex)
    md_system_assemblies_init(sys, gen, gen_count, transform, id, oper_count)
        -> md_system_assemblies_init(sys, gen, gen_count, transform, md_name8_source(id, oper_count), oper_count)
    and in the rows it is given, md_assembly_gen_t: .assembly_id = md_name8_make(str)
        -> .assembly_id = str
"""

import os
import re
import sys

SOURCE_EXT = ('.c', '.h', '.cpp', '.hpp', '.inl', '.cc')

NAMES = {
    'MD_LABEL': 'MD_NAME8', 'MD_LABEL_STR': 'MD_NAME8_STR',
}
for _f in ('t', 'key', 'len', 'str', 'eq', 'empty', 'make'): NAMES['md_label_' + _f] = 'md_name8_' + _f
for _f in ('t', 'len', 'str', 'make'): NAMES['md_label16_' + _f] = 'md_name16_' + _f

IDENT = re.compile(r'\b(' + '|'.join(sorted(NAMES, key=len, reverse=True)) + r')\b(\*?)(  +)?')
BY_HAND = re.compile(r'\b(?:md_system_infer_particle_types_from_labels|md_system_assemblies_init)\([^;]*;')
SCENE = re.compile(r'#include\s*[<"](?:gfx/)?(?:md_label|md_gl_label)\.h[>"]')


def rename(text):
    def one(m):
        new = NAMES[m[1]]
        # A column after it stays where it is
        pad = m[3] + ' ' * (len(m[1]) - len(new)) if m[3] else ''
        return new + m[2] + pad
    return IDENT.sub(one, text).replace('core/md_label.h', 'core/md_name.h')


def files_of(paths):
    for path in paths:
        if os.path.isfile(path):
            yield path
        for folder, _, names in os.walk(path):
            for name in sorted(names):
                if name.endswith(SOURCE_EXT): yield os.path.join(folder, name)


def main(argv):
    dry = '--dry-run' in argv
    paths = [a for a in argv[1:] if not a.startswith('--')]
    if not paths:
        sys.stderr.write(__doc__)
        return 2
    lines = files = 0
    for path in files_of(paths):
        with open(path, 'rb') as f: data = f.read()
        text = data.decode('utf-8', 'surrogateescape')
        if SCENE.search(text) or path.replace(os.sep, '/').endswith(('gfx/md_label.c', 'gfx/md_label.h')):
            print(f"{path}: uses the labels of a scene, left as it is")
            continue
        for m in BY_HAND.finditer(text):
            if '_source' not in m[0]: print(f"{path}:{text.count(chr(10), 0, m.start()) + 1}: by hand: {m[0].split('(')[0]}")
        new = rename(text)
        if new == text: continue
        n = sum(a != b for a, b in zip(text.split('\n'), new.split('\n')))
        print(f"{path}: {n} lines")
        lines, files = lines + n, files + 1
        if not dry:
            with open(path, 'wb') as f: f.write(new.encode('utf-8', 'surrogateescape'))
    print(f"{lines} lines in {files} files" + (", nothing written" if dry else ""))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
