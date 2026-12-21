# VIAL in ten minutes

VIAL is the language viamd's scripts and filters are written in. This guide is the short way in: what a script is, the handful of rules that the rest follows from, and one example of each. The reference (`vial_reference.md`) has every function, keyword and diagnostic; the design notes (`vial_design.md`) say why things are as they are.

The examples run on mdlib's test data, as the reference's do, and the test suite checks each line against the result written after it (`unittest/test_vial_spec.c`): `# on P` is a 15-residue alanine peptide with 38 frames, `# on T` a tubulin dimer with its ligands.

## A script

A script is Python to look at: names bound to expressions, one per line. Every top-level name is a result. viamd plots it, lists it and lets a representation use it. Hovering any expression in the editor shows its type and value and draws it in the 3D view.

```python
# on P
ca   = particle(name='CA')                 # -> set: a selection
ends = distance(ca[0], ca[14])             # -> float Å, frame: one number per frame, a time series
far  = max(ends, axis='frame')             # -> float Å, trajectory: one number for the run
```

Nobody says which is which: a value that reads positions is per frame, and one reduced over `axis='frame'` is of the whole run.

## Selecting

`particle(...)` picks particles by keywords, and gives one set. Keywords that are all given must all hold; a keyword's value may say `or`, `and` and `not`. Sets combine with the same three words.

```python
# on T
gtp    = particle(resname='GTP')                       # -> set
carbon = particle(element='C', chain='A')              # -> set
ends   = particle(name='N' or 'C', chain='A')          # -> set
side   = protein and not backbone                      # -> set: protein and backbone come predefined
near   = within(5.0, of=gtp)                           # -> set, frame: whatever is within 5 Å of GTP, in each frame
```

## One set, or one per unit

This is the rule to remember. `particle()` gives **one set**. Every other selector, `residue`, `part`, `polymer`, `molecule`, `chain`, `ring`, gives **an array of sets, one per unit**, even when one unit matches. The type says which: `set` or `set[n]`.

```python
# on T
lig   = particle(resname='GTP')            # -> set: 32 particles
ligr  = residue('GTP')                     # -> set[1]: an array of one residue
n     = count(lig)                         # -> 32: count is the particles of a set
m     = len(residue(chain='A'))            # -> 442: len is how many sets
sizes = count(residue(chain='A'))          # -> int[442]: the particles of each
one   = particle(residue(chain='A'))       # -> set: particle() merges an array into one set
```

A selector meets a set in two ways. `residue(s)` is the residues that share a particle with `s`, whole. `s.residue` is the same residues cut to `s`, and the dot is nothing but the keyword `scope=`: `s.residue('HIS')[0]` is `residue(scope=s, name='HIS')[0]`.

```python
# on T
shell = residue(within(5.0, of=particle(resname='GTP')))   # -> set[?], frame: whole residues near GTP
a     = chain('A')                                         # -> set
his   = a.residue('HIS')                                   # -> set[13]: the HIS within chain A
first = a.residue('HIS')[0]                                # -> set: the first of them
```

## Measuring

Geometry takes points. A set of several particles never quietly becomes one: say its centre, `.com`, or ask for the closest approach of two groups.

```python
# on T
gtp = particle(resname='GTP')
vlb = particle(resname='VLB')
d1  = distance(gtp.com, vlb.com)                       # -> float Å: centre to centre
d2  = distance(gtp, vlb, between='closest')            # -> float Å: the closest pair of particles
d3  = distance(gtp, vlb)                               # error E0302: 32 particles are not a point; the fix writes .com
```

A name in a subscript picks a particle within each set, so the same line measures one residue or every residue:

```python
# on P
rs  = residue[1:6]                                     # -> set[5]
tau = angle(rs['N'], rs['CA'], rs['C'])                # -> float[5] °, frame: N-CA-C in each residue
bb  = backbone_angles(residue)                         # -> float[15][3] °, frame: phi, psi, omega
```

## Per unit

Built-ins map over an array of sets by themselves. For your own measure, a comprehension always works, and a `def` whose parameter is annotated `set` is called once per set.

```python
# on P
rg    = gyration(residue)                              # -> float[15] Å, frame: one per residue
tall  = [max(r.z) - min(r.z) for r in residue]         # -> float[15] Å, frame

def height(r: set):
    return max(r.z) - min(r.z)

same  = height(residue)                                # -> float[15] Å, frame
fl    = rmsf(particle)                                 # -> float[153] Å, trajectory: one value per particle
per_r = mean(fl, by=residue)                           # -> float[15] Å: reduced in groups
```

A `for` loop works where its number of turns is known when compiling. Over data whose length changes per frame, use a comprehension, a reduction, or `fold(step, x, init, axis=0)` for a state carried from one element to the next.

## Over the frames

A reduction reduces every dimension of an array, as NumPy's does, but never the frames unless they are named.

```python
# on P
ca   = particle(name='CA')
ends = distance(ca[0], ca[14])                         # -> float Å, frame
avg  = mean(ends, axis='frame')                        # -> float Å, trajectory
hist = histogram(ends, bins=32, range=(0.0, 50.0))     # -> float[32], trajectory
ref  = at(ca.xyz, frame=0)                             # -> float[15][3] Å, static: the positions at frame 0
dev  = rmsd(ca, ref)                                   # -> float Å, frame
oops = mean(ends)                                      # warning W0410 -> float Å, frame: reduces nothing; axis='frame' was meant
```

## Units

Lengths are in Å, times in ps, angles in degrees and molar energies in kJ/mol. A number written in another unit is converted where it is written, a bare number beside a quantity is in VIAL's unit, and a ratio of two quantities is a plain number.

```python
# on P
ca    = particle(name='CA')
d     = distance(ca[0], ca[14])                        # -> float Å, frame
close = d < 1.2 nm                                     # -> bool, frame: 1.2 nm is 12 Å
also  = d < 12.0                                       # -> bool, frame: the same test
in_nm = d / 1 nm                                       # -> float, frame: the distance in nanometres
t_ns  = time() / 1 ns                                  # -> float64, frame
flat  = cos(angle(ca[0], ca[1], ca[2]))                # -> float, frame: an angle carries its unit
right = sin(90 deg)                                    # -> 1.0: a number without a unit would be radians
```

## What is published

Every top-level name is published, with two exceptions that are not errors: a name that starts with `_`, and a value whose length changes from frame to frame, which cannot be a series. Both are still computed for what reads them.

```python
# on P
ca    = particle(name='CA')
_p    = particle.xyz                                   # -> float[153][3] Å, frame: private
near  = residue(within(6.0, of=ca[7]))                 # -> set[?], frame: a selection is published whatever its length
rows  = distance(near.com, ca[7])                      # warning W0401 -> float[?] Å, frame: not published
n     = len(near)                                      # -> int, frame: published
```

## When it does not compile

A diagnostic has a code, a message and, where there is one, a fix that the editor can apply. The ones met first:

| Code | Says | Do |
| --- | --- | --- |
| E0302 | a set of several particles is not a point | `.com`, or `between='closest'` |
| E0301 | two shapes do not broadcast | `d[:, None]`, or reduce one |
| E0318 | sets of different sizes do not form one array | annotate the parameter `r: set`, or use a comprehension |
| E0313 | `len` of one set | `count(s)` |
| E0205 | a bare number in a selector | `residue(id=5)` for the file's number, `residue[4]` for the fifth |
| W0401 | a value whose length changes is not published | reduce it, or name it `_x` |
| W0410 | a reduction that reduces nothing | `axis='frame'` |
