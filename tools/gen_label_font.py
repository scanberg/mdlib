#!/usr/bin/env python3
"""Generates the font of the labels (md_label.h): src/gfx/md_label_font.r8, a texture of all characters, and
src/gfx/md_label_font.inl, where each of them is in it.

A texel has no coverage but the distance to the outline of its character, by which the text is sharp at sizes far above the one it is
made at, and has a halo for nothing. The distances are exact: of the outlines in the font, without its hints, and not of an image.

The font is DejaVu Sans, whose license (ext/dejavu/LICENSE) goes with what is made from it. The file is not in the repository, matplotlib
comes with it.

    python3 tools/gen_label_font.py DejaVuSans.ttf [--em 32] [--range 5] [--sheet sheet.png]

It needs numpy and fontTools, and Pillow for the sheet.
"""

import argparse, hashlib, os, sys
import numpy as np
from fontTools.ttLib import TTFont
from fontTools.pens.recordingPen import DecomposingRecordingPen

# What labels are made of: names, numbers, units, and what those of electronic structure are written with
CHARACTERS = (
    [chr(c) for c in range(0x20, 0x7F)] +                       # ASCII
    [chr(c) for c in range(0xA1, 0x100) if c != 0xAD] +         # Latin-1, for names. Not the soft hyphen
    [chr(c) for c in range(0x391, 0x3CA) if c != 0x3A2] +       # Greek
    list("\u03d1\u03d5\u03f5") +                                # The other theta, phi and epsilon
    list("\u2010\u2011\u2012\u2013\u2014\u2018\u2019\u201c\u201d\u2020\u2021\u2022\u2026\u2032\u2033") +  # Dashes, quotes, dagger, primes
    [chr(c) for c in range(0x2070, 0x208F) if c not in (0x2072, 0x2073)] +  # Super- and subscripts: digits, signs, i and n
    list("\u2190\u2191\u2192\u2193\u2194\u21cc") +              # Arrows
    list("\u2202\u2206\u2207\u2212\u221a\u221e\u2220\u2248\u2260\u2264\u2265\u27e8\u27e9"))  # Signs
MISSING = 0x25A1            # An empty box, in place of what is not there. The first one of the table
ALIASES = {0xA0: 0x20}      # Drawn as another one
WIDTH   = 256


def outline(glyphs, name):
    """The contours of a glyph as line segments (n, 2, 2) in the units of the font"""
    pen = DecomposingRecordingPen(glyphs)
    glyphs[name].draw(pen)
    segments, at, start = [], None, None
    def line(p):
        nonlocal at
        if p != at: segments.append((at, p))
        at = p
    for op, args in pen.value:
        if op == 'moveTo':
            at = start = args[0]
        elif op == 'lineTo':
            line(args[0])
        elif op == 'qCurveTo':
            points = list(args)
            if points[-1] is None:          # No point of it is on the curve
                points = points[:-1]
                at = start = tuple((np.array(points[-1]) + points[0]) / 2)
                points.append(start)
            for i, c in enumerate(points[:-1]):
                end = points[-1] if i == len(points) - 2 else tuple((np.array(c) + points[i + 1]) / 2)
                a, c, b = np.array(at, float), np.array(c, float), np.array(end, float)
                for t in np.linspace(0, 1, 17)[1:]:
                    line(tuple((1 - t) ** 2 * a + 2 * t * (1 - t) * c + t * t * b))
        elif op == 'closePath':
            line(start)
        else:
            raise ValueError(f"{name}: {op}")
    return np.array(segments, float).reshape(-1, 2, 2)


def distances(segments, x, y):
    """The distance to the outline at each point of a grid, above 0 inside of it"""
    p = np.stack(np.meshgrid(x, y), -1)[:, :, None]             # (h, w, 1, 2)
    a, b = segments[:, 0], segments[:, 1]
    d = b - a
    t = np.clip(((p - a) * d).sum(-1) / (d * d).sum(-1), 0, 1)
    near = np.sqrt((((a + t[..., None] * d) - p) ** 2).sum(-1).min(-1))
    # How often the contours go around it, by where they cross the ray to its right
    up, down = (a[:, 1] <= p[..., 1]) & (b[:, 1] > p[..., 1]), (a[:, 1] > p[..., 1]) & (b[:, 1] <= p[..., 1])
    side = d[:, 0] * (p[..., 1] - a[:, 1]) - (p[..., 0] - a[:, 0]) * d[:, 1]
    winding = (up & (side > 0)).sum(-1) - (down & (side < 0)).sum(-1)
    return np.where(winding != 0, near, -near)


def main():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('font')
    ap.add_argument('--em', type=int, default=32, help="texels of an em")
    ap.add_argument('--range', type=int, default=5, help="texels from the outline to the ends of what a texel can say")
    ap.add_argument('--out', default=os.path.join(root, 'src', 'gfx'))
    ap.add_argument('--sheet', help="the texture as an image, to look at")
    args = ap.parse_args()

    font   = TTFont(args.font)
    cmap   = font.getBestCmap()
    glyphs = font.getGlyphSet()
    upem   = font['head'].unitsPerEm
    scale  = args.em / upem
    cap    = font['OS/2'].sCapHeight if getattr(font['OS/2'], 'sCapHeight', 0) else font['glyf'][cmap[ord('H')]].yMax

    codes = [MISSING] + sorted(set(ord(c) for c in CHARACTERS))
    lost  = [c for c in codes if c not in cmap]
    if lost: sys.exit("not in the font: " + ' '.join('U+%04X' % c for c in lost))

    # Each at whole texels. The same outline is there once: the Greek capitals which are Latin ones
    entries, images, low, high = [], {}, 0.0, 0.0
    for code in codes:
        name = cmap[code]
        seg  = outline(glyphs, name) * scale
        advance = glyphs[name].width * scale
        if len(seg) == 0:
            entries.append((code, None, 0, 0, advance))
            continue
        lo, hi = seg.min((0, 1)), seg.max((0, 1))
        low, high = min(low, lo[1]), max(high, hi[1])
        # With a texel more than the range about it, for the ends of a halo to be within its own
        x0, y0 = np.floor(lo).astype(int) - args.range - 1
        x1, y1 = np.ceil(hi).astype(int) + args.range + 1
        d = distances(seg, np.arange(x0, x1) + 0.5, np.arange(y0, y1) + 0.5)
        image = np.clip(np.rint(d / args.range * 127.0) + 128, 1, 255).astype(np.uint8)     # 128: on the outline
        key = (image.shape, image.tobytes())
        images.setdefault(key, image)
        entries.append((code, key, x0, y0, advance))

    # In rows, the tallest first. What no character covers is 0: as far outside as can be
    order, place, x, y, row = sorted(images, key=lambda k: (-k[0][0], -k[0][1])), {}, 0, 0, 0
    for key in order:
        h, w = key[0]
        if x + w > WIDTH: x, y, row = 0, y + row, 0
        place[key] = (x, y)
        x, row = x + w, max(row, h)
    atlas = np.zeros((y + row, WIDTH), np.uint8)
    for key, (x, y) in place.items():
        atlas[y:y + key[0][0], x:x + key[0][1]] = images[key]

    sha = hashlib.sha256(open(args.font, 'rb').read()).hexdigest()
    version = font['name'].getDebugName(5)
    lines = [
        "// Generated by tools/gen_label_font.py from DejaVu Sans, do not edit. Its license is in ext/dejavu/LICENSE.",
        f"// {version}, sha256 of the file {sha}",
        "// The texture is md_label_font.r8, its first row the lowest one of the characters.",
        "",
        f"#define LABEL_FONT_WIDTH  {atlas.shape[1]}",
        f"#define LABEL_FONT_HEIGHT {atlas.shape[0]}",
        f"#define LABEL_FONT_EM     {args.em}",
        f"#define LABEL_FONT_RANGE  {args.range}",
        f"#define LABEL_FONT_CAP    {cap / upem:.6f}f  // Height of a capital, of an em",
        f"#define LABEL_FONT_LOW    {-low / args.em:.6f}f  // How far the lowest character goes below the line, of an em",
        "",
        "// By their code but for the first, which is drawn for what is not there: x, y, width and height in the texture, x and y of that",
        "// from where the character is written, in texels, and how far the next one is, of an em",
        "static const md_label_glyph_t label_font_glyphs[] = {",
    ]
    table = {}
    for code, key, x0, y0, advance in entries:
        rect = (*place[key], key[0][1], key[0][0]) if key else (0, 0, 0, 0)
        table[code] = "%3d, %3d, %2d, %2d, %3d, %3d, %.6ff" % (*rect, x0, y0, advance / args.em)
    for code, other in ALIASES.items(): table[code] = table[other]
    for code in [MISSING] + sorted(c for c in table if c != MISSING):
        lines.append("    {0x%04X, %s}," % (code, table[code]))
    lines.append("};")
    with open(os.path.join(args.out, 'md_label_font.inl'), 'w', encoding='ascii', newline='\n') as f: f.write('\n'.join(lines) + '\n')
    with open(os.path.join(args.out, 'md_label_font.r8'), 'wb') as f: f.write(atlas.tobytes())
    print(f"{len(table)} characters, {len(images)} images, {atlas.shape[1]} x {atlas.shape[0]} texels ({atlas.size / 1024:.0f} kB), "
          f"from {low / args.em:.3f} to {high / args.em:.3f} em, capitals {cap / upem:.3f} em")
    if args.sheet:
        from PIL import Image
        Image.fromarray(atlas[::-1]).save(args.sheet)


if __name__ == '__main__':
    main()
