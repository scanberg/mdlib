# VIAL language reference

VIAL as implemented in mdlib (`src/vial`). Every example ends with its expected result, and the test suite runs them all (`unittest/test_vial_spec.c`).

New to VIAL: read `vial_guide.md` first, which is short. Why something is as it is: `vial_design.md`. Looking a function up: the Index of functions near the end, which is generated from the implementation.

## How to read this reference

Examples run on two structures from mdlib's test data, and each example line ends with the result the test suite expects.

| Name | File | What it holds |
| --- | --- | --- |
| T | `test_data/tubulin-A-B.pdb` (PDB 4EB6) | Tubulin with vinblastine, X-ray, no hydrogens. Chain A: 433 amino acids numbered 1–440 with 39–45 missing; GTP 501, MG 502, SO4 503 and 504, waters 601–605. Chain B: 432 amino acids numbered 1–442, skipping 45–46 and 361–368 as alpha tubulin's numbering does, its backbone bonded across; GDP 501, SO4 502, waters 601–603. Chain C: vinblastine, VLB 503. Some residues have alternate locations. 18 parts: two peptide strands, chain A's in two segments over its gap, six ligands, one ion and eight waters; 17 molecules |
| P | `test_data/1ALA-560ns.pdb` | A 15-residue alanine peptide with hydrogens: 153 particles, 38 frames. The file gives no chain ids, so P has no chains; its strand is one part and one molecule |

A comment above each example names its structure: `# on T` or `# on P`.

| Comment | Means |
| --- | --- |
| `# -> float[433][3] Å` | the type: dtype, shape, unit |
| `# -> 442` | the value |
| `# -> float Å, frame` | type and stage; where no stage is written, it is not checked |
| `# -> float Å, trajectory, per frame` | a trajectory value that keeps the frame |
| `# -> float[n] Å` | a letter as an extent is not checked |
| `# error E0301` | compiling fails with this code |
| `# warning W0501 -> float ?` | it compiles, with this warning and this type |
| a warning the comment does not list | fails the test, so every warning an example gives is written down |
| `a, b = … # -> set[424] and set[424]` | tuple unpacking: one type per name, in order |
| pass 2 | the pass, checked where it is written |
| `# warning W0201` with no type | only the warning is checked |
| ; R0101 in frames where … | a runtime code, checked on the frames the comment names |
| a code block | one script, unless its first comment says `with the names above`, which continues the block before |
| text after a colon, or after a comma that follows the type | commentary, not checked |
| a line with no expectation | an illustration, not checked |
| `# on T`, `# on P` | the structure from here on; `# on a run with an energy file` has no test file yet |

The counts come from the files, as mdlib loads them: it keeps only the first alternate location, so T's protein has 6,784 particles rather than 6,799 records. T has a CRYST1 cell of 64.7 × 129.7 × 252.8 Å, so, like any system with a unit cell, it is periodic and distances use the minimum image. The examples on T stay well under half the box; a test of long distances turns periodicity off for the system, which a user can do too.

## Lexical structure and statements

A script is a Python 3 module: UTF-8 text, `#` comments, indentation for blocks, and Python's rules for names and literals. There are two additions, both where Python's grammar has no meaning: the inclusive range `a..b`, and a unit after a number, `10 ns`.

### Literals and operators

| Form | Examples | Notes |
| --- | --- | --- |
| Integers | `42`, `1_000_000` | 32-bit |
| Floats | `0.5`, `1e-3` | Stored in 32 bits |
| Quantities | `10 ns`, `0.5 nm`, `90 deg`, `1.5 kJ/mol`, `2 'kJ/(mol*nm^2)'` | A number with its unit, one atom, held in VIAL's unit for it: see Units |
| Strings | `'CA'`, `"GTP"` | Names and labels; no f-strings |
| Booleans | `True`, `False` |  |
| None | `None` | The absent default, as in `between=None` |
| Identity | `x is None`, `x is not None` | Compile-time only: `is` compares with `None` or a static value |
| Arrays | `[45, 48, 112]`, `[5.0, 0.0, 2.3]` | Every item has one type |
| Tuples | `(0.0, 20.0)` | For pair arguments and several return values |
| Inclusive ranges | `10..20` | Filter values and `in` tests. Binds looser than arithmetic and tighter than comparisons, so `1..n+1` is `1..(n+1)` |
| Arithmetic | `+ - * / // % **` | Elementwise on arrays |
| Matrix product | `a @ b` | Binds as `*` does, as in Python |
| Comparisons | `< <= > >= == !=`, chained | Elementwise on arrays |
| Membership | `x in 10..20`, `x not in names` |  |
| Logic | `and`, `or`, `not` | Scalars as in Python, stopping early. Elementwise on bool arrays; intersection, union and complement on sets |
| Bits | `& \| ^ ~ << >>` | Integers only |
| Other | `a if c else b`, `x[i]`, `f(x, k=v)`, `x.p` | A dot is a closed list, not a method call: `.xyz`, `.x`, `.y`, `.z`, `.com` and `.T` are the properties, and a selector after a dot, `s.residue[i]`, picks within each set (see Indexing). Any other `.f` is E0319, with the fix `f(x)` |

- A number followed by `..` ends there, so `1..4` is a range, not `1.` and `.4`. Ranges of floats, such as `0.0..5.0`, are allowed in `in` tests.
- `int` with `float` gives `float`. `/` always gives `float`; `//` keeps `int`.
- `sum` of a bool array is an `int`.

### Statements

| Statement | Status | Notes |
| --- | --- | --- |
| Assignment, tuple unpacking | Supported | A top-level name is bound once (E0305) |
| `def`, `return`, defaults, keyword arguments, docstrings | Supported | Specialized per call. No recursion (E0802). A `return` outside a def, at top level or in a top-level loop, is E0101, as Python refuses it. A def may be nested in another and read its names; it cannot be returned or stored, but may be passed to `fold` as its step. Calling a def that came as an argument is not supported yet (E0801). Parameters may be annotated with a kind, which maps a call over arrays; see Mapping a def over arrays |
| `if`, `elif`, `else` | Supported | At top level the condition must be static (E0403); inside functions it may change per frame. Code that a static condition does not reach, the untaken branch of an if or a ternary and what follows a return taken on a static condition, is parsed and its names checked, but not type-checked. A condition on an array is E0303, which points to `where()`. A ternary `a if c else b` on a frame-stage scalar is allowed anywhere and lowers to `where()` |
| `for`, `break`, `continue` | Supported | Over a range, an array or a set; over a set, each particle as a one-particle set. A loop is unrolled when compiling, so how many turns it runs must be known then: a range of constants, an array of static extent or a selection, up to 4096 turns; over a per-frame selection it is E0801, and a comprehension, a reduction or `fold(step, x, init, axis=0)`, for a state carried from one element to the next, runs over any number. A name bound before the loop that the body binds again accumulates, at top level too: `t = 0` and `t = t + q` in the body give the sum, and `t` after the loop is the last value. The loop variable, and a name first bound in the body, belong to the loop: at top level they are not published, and do not count for E0305. `break` and `continue` take a static condition (E0403), since every frame runs the same turns |
| List comprehensions | Supported | They build an array whose first dimension is what they iterate over; a nested comprehension adds a dimension per level. An `if` clause gives a dynamic extent |
| `pass` | Supported |  |
| `assert c, 'message'` | Supported | c must be static; when it is false, compiling fails with E0314 and the message, at the user's call. A condition that changes per frame is E0403. The prelude uses it to refuse unknown options |
| Augmented assignment `x += 1` | Supported | `x = x + 1`, in a def or a loop body. At top level outside a loop it rebinds a name: E0305 |
| `while` | Not yet | Parsed; E0801 |
| Item assignment `a[i] = x` | Not yet | Parsed; E0801 |
| Classes, `import`, `lambda`, exceptions, generators, `global`, decorators, `with`, `async`, dicts, set literals, `*args`, \*\*kwargs, `print` | Never | E0803 names the construct |

### Examples

```python
# on T
n    = len(residue(chain='A'))                # -> 442: 433 amino acids, GTP, MG, two SO4, five waters
a    = residue(id=36..48, chain='A')             # -> set[6]: 39 to 45 are missing
ok   = 2 < n <= 500                             # -> True
big  = 1_000_000                                # -> 1000000
ids  = [45, 48, 112]                            # -> int[3]
n += 1                                          # error E0305
t    = 0
for r in residue(chain='A', kind='amino_acid')[0:3]:
    t += count(r)                               # accumulates: the loop is unrolled
heavy = t                                       # -> 28

def centre_distance(a, b):
    """Distance between the centres of mass of a and b."""
    return distance(a.com, b.com)

d    = centre_distance(particle(resname='GTP'), particle(resname='GDP'))   # -> float Å

def halve(x):
    while x > 1.0:                              # error E0801: until while is supported
        x = x / 2.0
    return x
```

## Types and how they print

A type is a dtype, a shape and a unit, printed C-style: `float[433][3] Å`. Shapes, indexing, broadcasting and reductions follow NumPy. The frame is not a dimension: a frame value is an array that exists once per frame.

| Printed | Means |
| --- | --- |
| `float` | a scalar with no unit |
| `float Å` | a scalar length |
| `float[433] Å` | 433 lengths |
| `float[433][3] Å` | 433 positions; the last dimension runs fastest |
| `float[?][3]` | the first extent is known only per frame |
| `set`, `set[433]`, `set[14][4]` | one set; 433 sets; 14 matches of four particles each |
| `float ?` | a unit that is unknown, or was dropped after a mismatch |
| `float Å \| missing` | lengths that may be missing in some frames or entries; they carry a validity bitmask |
| `float[4..14][3] Å` | inside a mapped call: an extent that changes from call to call, shown with its range |
| `float64 ps` | `time()`, the one 64-bit value |

### Dtypes

| Dtype | Holds |
| --- | --- |
| `bool` | true or false |
| `int` | 32-bit integers |
| `float` | 32-bit values |
| `str` | names and labels; never published |
| `set` | a set of particles |
| `range` | an inclusive range of values |
| `drawing` | lines, shapes and labels for hover; never published |

`int` with `float` gives `float`. A number literal takes the dtype of the array it meets when both are integers or both are floats, as NumPy 2 does, so `0.5 * a` keeps a float array's dtype, and 0.5 times an int array is float. Reductions, including those over frames, accumulate in 64 bits internally and round once at the end, and an integer result that does not fit in 32 bits is R0102. `time()` is the one 64-bit value, since a 32-bit float resolves a 10 µs run to about 1 ps; what is computed from it alone stays 64-bit and rounds to 32 bits where it meets other data.

Float arithmetic is IEEE 754 single precision, rounded once per operation, except that `a * b + c` on values of a frame may be fused into one rounding; the compiler decides where, the same way on every platform. Powers and functions of a float, such as `sqrt`, `exp` and `sin`, are computed in 64 bits and rounded once to 32, and `x ** 2` is `x * x`. A bare number beside a 64-bit value is 64-bit, so `time() + 0.1` adds 0.1 and not the float nearest it. A value known when compiling is computed exactly as evaluation computes it, so `0.1 + 0.2 == 0.3` is `True` here, as it is for float32 in NumPy, and what hover shows and what a static `if` decides are the values the script gives.

### Dimensions

- Broadcasting is NumPy's: shapes align from the right, a dimension of 1 stretches, and equal extents pair in order. Anything else is E0301.
- `axis=` takes an int, negative from the end, or a tuple. `.T` reverses the dimensions, and `a[:, None]` adds one.
- Reductions reduce every dimension by default, as in NumPy. The frame is the exception: it is only reduced when named, `axis='frame'`.
- Positions and other 3-vectors are a last dimension of 3. `x.xyz` is the coordinates of x: a set's positions, or x itself when it is already coordinates. `x.x`, `x.y` and `x.z` are `x.xyz[..., 0]`, `[..., 1]` and `[..., 2]`, so they work on sets and arrays alike. These four are the only coordinate properties: VIAL has no swizzles, and `c.xy` is an unknown name (E0201) with the fix `c[..., 0:2]`.
- Every dimension can carry a description of what it runs over, such as the residues of chain A, a pattern's matches, or x, y and z. Descriptions give labels in plots and exports, show in hover, and are the identity that `fl[r]`, `by=`, `spread`, `fit(on=)` and `common` need; those refuse an array without one (E0311). Descriptions never refuse arithmetic. Two dimensions of equal extent that describe different particles or units, paired by position, give W0605 and run, unless both derive from slices of one array or set, through elementwise operations, .xyz, fit() and calls, such as c\[1:\] - c\[:-1\] or ca\[0:7\].xyz against ca\[8:15\].xyz; or both come from one common() call; or a zip in a comprehension pairs them.
- A result's labels come from the inputs that have each dimension; an extent of 1 or a missing dimension does not count. One such input gives its labels, inputs that describe the same units keep them, and inputs that describe different units give pair labels such as `MET1/A–GLU3/A`. Hover says what was paired with what, for example “dim 0: residues 1–4 of chain A with residues 1–4 of chain B”.
- A value has at most six dimensions (E0308).
- A dynamic extent `?` has an identity, the selection that produced it. Elementwise operations, `.com`, `.xyz`, indexing by a set, `particle(x)`, per-particle properties such as mass(), and shape() keep it. A slice by fixed offsets, such as \[1:\] or \[:-1\], gives a related identity, ?−1, which pairs with any slice of the same ? and length, so c\[1:\] - c\[:-1\] and diff() work on a dynamic extent. Other slicing, a comprehension with an `if`, and a new selector give a new one. Two different `?` never broadcast (E0301).

```text
c : float[433][3] Å                                    frame
    dim 0   433   residue of chain A: MET1/A … VAL440/A   (ids 1–440; 39–45 missing)
    dim 1     3   x, y, z
    float32, row-major, 5.2 KB per frame; stored as float[1][433][3], the frame outermost
```

### Units

- **One unit for each dimension.** VIAL holds every length in Å, every time in ps, every angle in degrees and every molar energy in kJ/mol, and what is made of them alike: Å/ps, Å³, 1/ps, kJ/(mol*Å). A value that comes in another unit is scaled once, where it comes to be: a literal, so `0.5 nm` is 5 Å and `10 ns` is 10000 ps; a product or a ratio; an attribute a file gives in nm. So two lengths always add and compare as they are, a ratio of two of them is a number, `1 nm / 1 Å` is 10 and `time() / 1 ns` the time in nanoseconds, and what a script publishes is in these units. Showing a value in another unit is the viewer's choice, not the script's.
- What a simulation does not write in several units has no scale of VIAL's and stays in the unit it came in: a charge or a dipole (`e`, `'D'`), an energy of one particle (`'eV'`, `'hartree'`), a mass, a pressure. Between two of these of one dimension, `+`, `-`, comparisons and `in` convert the right to the left's unit, as a float: `1 'bar' + 1 'Pa'` is 1.00001 bar. Incompatible units give W0501, and the result's unit becomes unknown, so later steps do not warn again.
- A bare number, and an array built by zeros, ones or full without unit=, takes the unit the operation expects, in VIAL's unit for it. That is the other operand's in `+`, `-`, comparisons, `min`, `max`, `where` and `clip`, so `dg < 12.0` is 12 Å and `0.5 nm + 2.0` is 7 Å; and the parameter's declared unit elsewhere, such as Å for a point, the radius of `within` and the `range` of a histogram. In `*` and `/` it has no unit.
- Trigonometric functions take angles in any angle unit, and a number without a unit as degrees, unlike Python's: `sin(90)` is 1. The angles VIAL gives, from `angle`, `dihedral` and `acos`, carry their unit, so `cos(angle(a, b, c))` needs no conversion. A formula in radians says so, `sin(pi / 2 * 1 rad)`: a float that has no unit because it is `pi` or because units cancelled, as in `sin(q * d)` with q in `'1/Å'`, is read as degrees too, with W0504. `exp`, `log` and the like take values without a unit; anything else gives W0501.
- `unitless(x)` drops the unit on purpose, without a warning: the number in VIAL's unit, so `unitless(3 nm)` is 30.
- A number followed by a unit is a quantity literal: `10 ns`, `0.5 nm`, `90 deg`, `1.5 kJ/mol`. The space is optional, `10ns`, and the quantity is one atom, so `t / 2 ps` is `t / (2 ps)` and `-10 ns` is minus ten nanoseconds.
- The unit is one name from a fixed table, or for anything else a string in md_unit's notation, `0.0083145 'kJ/mol/K'` or `2 'kJ/(mol*nm^2)'`. A string that is not a unit is E0502. Two names of the table hold a slash, `kJ/mol` and `kcal/mol`, the energies of a simulation; after any other unit a slash divides, as it does anywhere, so `10 nm/t` divides by the variable `t` and `1.5 kJ/K` by a name `K`, which is E0201 with the string as its fix when nothing binds it. A unit name means a unit only right after a number, and Python's grammar gives a number followed by a name no other meaning, so `ps = ...` remains an ordinary variable while `10 ps` is ten picoseconds.
- Units are not values: `10 * ns` is an unknown name (E0201), with the fix `10 ns`. To give a computed value a unit, multiply by a quantity, `x * 1 nm`, which is x times 10 Å.
- A float needs digits in its exponent, so `2e5` is a float and `2e` is two elementary charges.

| Unit names | Unit |
| --- | --- |
| `Å`, `angstrom` | ångström; `A` is the ampere, as in md_unit, so it is not a spelling of Å |
| `nm`, `pm` | nanometre, picometre; held in Å |
| `fs`, `ps`, `ns`, `µs` (also `μs`, `us`) | time, held in ps |
| `deg`, `rad` | angles, held in degrees |
| `K` | kelvin |
| `e` | elementary charge |
| `u` | atomic mass unit, the dalton |
| `kJ`, `kcal` | energy of one particle or system |
| `kJ/mol`, `kcal/mol` | molar energy, held in kJ/mol |

```python
# on T
res_a = residue(chain='A', kind='amino_acid')          # -> set[433]
vlb   = particle(resname='VLB')                        # -> set
c     = res_a.com                                       # -> float[433][3] Å
cv    = vlb.com                                          # -> float[3] Å
d     = distance(c, cv)                                  # -> float[433] Å
o     = distance(c, [0.0, 0.0, 0.0])                     # -> float[433] Å
z     = c.z                                              # -> float[433] Å
mid   = mean(c, axis=0)                                  # -> float[3] Å
all_  = mean(c)                                          # -> float Å: every dimension, as in NumPy
dm    = distance(c[:, None], c[None, :])                 # -> float[433][433] Å: a distance matrix by broadcasting
sym   = dm - dm.T                                        # -> float[433][433] Å
step  = c[1:] - c[:-1]                                   # -> float[432][3] Å
bad   = d + c                                            # error E0301: float[433] and float[433][3] do not broadcast
sc    = d[:, None] * c                                   # -> float[433][3] Å²
g     = distance(residue(id=501, chain='A').com, cv)      # -> float[1] Å
nope  = distance(res_a, vlb)                             # error E0302: residues of several particles are not points

gtp   = particle(resname='GTP').com                    # -> float[3] Å
gdp   = particle(resname='GDP').com                    # -> float[3] Å
dg    = distance(gtp, gdp)                               # -> float Å
near  = dg < 12.0                                        # -> bool: 12.0 is read as Å
near2 = dg < 1.2 nm                                      # -> bool: the same test, 1.2 nm is 12 Å
short = dg < 1.2 * nm                                    # error E0201: nm is a unit, not a name; 1.2 nm
half  = 0.5 nm                                           # -> float Å: 5 Å, a length is held in Å
sum_l = 1 nm + 5 Å                                       # -> 15: no unit is converted, and none truncated
ratio = 1 nm / 1 Å                                       # -> 10.0: a ratio of two lengths is a number
in_nm = dg / 1 nm                                        # -> float: the distance in nanometres
t_ns  = time() / 1 ns                                    # -> float64, frame: the time in nanoseconds
bent  = angle(gtp, gdp, cv) > 90 deg                     # -> bool
rate  = dg / 2 ps                                        # -> float Å/ps: dg / (2 ps)
e_mol = 1.5 kJ/mol                                       # -> float kJ/mol
e_cal = 1 kcal/mol                                       # -> float kJ/mol: 4.184 of them
k_b   = 0.0083145 'kJ/mol/K'                             # -> float kJ/(mol*K): a compound unit is a string
k_f   = 2 'kJ/(mol*nm^2)'                                # -> float kJ/(mol*Å²): 0.02 of them
e_str = 1.5 'kJ/mol'                                     # -> float kJ/mol: the same unit as e_mol, as a string
gap   = 1.5 kJ / K                                       # error E0201: K is a unit, not a name; the fix is 1.5 'kJ/K'
ps    = 2.0                                              # -> float: ps is a name from here on, and 10 ps still ten picoseconds
v_ps  = 10 nm / ps                                       # -> float Å: divided by the name, 50 Å
p_bar = 1 'bar' + 1 'Pa'                                 # -> float bar: a pressure stays as written, and the right converts to the left's
badu  = 1.5 'kJ/mool'                                    # error E0502: 'kJ/mool' is not a unit
scaled = dg / 10.0                                       # -> float Å
mixed = dg + angle(gtp, gdp, cv)                         # warning W0501 -> float ?
sw    = 1 / (1 + exp((dg - 4.0) / 0.5))                  # warning W0501 -> float ?: exp of a length
sw2   = 1 / (1 + exp(unitless(dg - 4.0) / 0.5))          # -> float
s90   = sin(90)                                          # -> 1.0: a number without a unit is in degrees
sdeg  = sin(90 deg)                                      # -> 1.0
srad  = sin(pi / 2 * 1 rad)                              # -> 1.0
spi   = sin(pi / 2)                                      # warning W0504 -> float: of 1.57 degrees
```

## Stages

Every value has one of three stages, inferred from what it reads. Nobody declares a stage; hover and a mark in the gutter show it.

| Stage | Reads | Computed | Typical sources |
| --- | --- | --- | --- |
| static | the topology and constants | once, when compiling, or for `at()` once before the frames | selectors, literals, `smiles()`, `at(x, frame=k)`, values pinned from another system |
| frame | one frame | once per frame | `.xyz`, `attr()`, `within()`, anything that uses them |
| trajectory | many frames | over the frames it needs | reductions with `axis='frame'`, `histogram` over frames, `smooth`, `autocorrelation` |

- A value's stage is the latest stage among its inputs and its operation. A trajectory value that keeps the frame axis, as `smooth()` gives, is marked per frame.
- A frame value carries the frame axis, and every operation maps over it unless the operation names it.
- A value's pass is the read over the trajectory in which it is complete. Static values are pass 0, and frame values are pass 1 at the earliest. A frame value, a fold, and a reduction that streams over frames, such as `mean` or `histogram` with `axis='frame'`, are complete in the same pass as their latest input. A bounded window, as in `smooth` and `derivative`, also stays in its input's pass: what reads it waits until the window has arrived, as long as frames arrive in order. A value that reads a finished whole-trajectory result of pass k, such as `ends - mean_e`, is pass k + 1, since that result is known only when pass k ends. An operation on whole-trajectory results with no frame axis, such as `eigh(C)`, keeps pass k. So `ends` and `mean_e` are pass 1; `dev = ends - mean_e` and `mean(dev, axis='frame')` are pass 2; `ends - previous(ends)` and `ends - smooth(ends, 5)` are pass 1. Hover and the IR dump show the pass, and more than three passes is W0406.
- A frame value is published as a series, which needs one shape: a value whose length changes per frame is not published, and W0401 says so. It is no error: the value is computed for what reads it, and for hover. Selections are the exception: a frame-stage set or array of sets is published as a recipe and evaluated for the frame being shown.
- A value from another system must be pinned to one of its frames with `at()` (E0402).
- `at(x, frame=k)` is static: it is evaluated once, in a step before evaluation reads any other frame, by reading frame k, and remembered, so compiling never waits for a frame. The checker uses the remembered value once there is one; until the first evaluation it knows its type but not its value. `x` may depend on static values and on frame k alone: a trajectory value or another `at()` inside it is E0404, and a k past the run's last frame is E0405. `at(x, time=t)` reads the frame closest to t on the run's time axis, t a time such as `10 ns`, or ps without a unit, as `time()` gives it; equally close frames give the earlier, and a t outside the run, before its first frame or past its last by more than half a frame, is E0405. Hover on either names the frame it reads and the run's time there: `frame 12, t = 1200 ps`. `at()` takes `frame=` or `time=`, one of them (E0204). A dynamic selection is pinned the same way: `residue(at(within(5.0, of=x), frame=0))` is the residues near x as they were at frame 0, where `residue(within(5.0, of=x))` follows x.
- A value can be missing in a frame: an empty set where a point is needed, a group with no values, a position outside a dynamic extent (R0101), an integer out of range (R0102), or a set empty in that frame under `between=`. Evaluation goes on. A value that may be missing has an optional type, shown in hover as `float[433] | missing`, and carries a validity bitmask whatever its dtype, float included; a value the compiler knows is always present carries none. `missing_where(c, x)` marks values missing, `valid(x)` gives the mask as a bool array, and `filled(x, v)` replaces missing values and drops the mask. Elementwise operations are missing where an input is, `where` only if the side it takes is, or its condition; reductions skip missing entries and frames and count them, published series show gaps, and W0405 is given at compile time, once per statement, where a value may be missing; values computed from it do not warn again. By default a fold skips a frame whose input is missing: `step` is not called and the state carries over. NaN from arithmetic is a value, not missing, and reductions do not skip it, so a bug shows as NaN.
- `fold(step, x, init)` keeps one state from frame to frame, in order. `fold(step, x, init, axis=0)` is the same step along the first dimension of an array within a frame, where the frames are not involved: see Frames. A bare number as `init` takes the unit the step gives it.
- Over the frames: With skip=False, step is also called for a frame whose x is missing, and the state may hold missing values. An init that is a frame value is taken from the first frame where it is present. Folds run once over the whole run and their per-frame results are stored, so evaluating a subset of frames reads them rather than running the fold again. Its result is a trajectory value per frame, and it is the only operation that needs frames in order.
- Everything evaluated within a frame-stage scope is frame stage.
- Only published and hovered values are computed.
- Hover shows an expression's type and value and draws it: sets as their particles, points as markers, and what `angle`, `dihedral`, `within` and `shown()` draw. A set's value is described rather than listed: its shape, then what each set is when they are alike, a particle by its name or a whole residue, ring, chain or molecule, else their sizes: `60 × (N, CA, C)` for `residue('ALA')[['N', 'CA', 'C']]`, `60 residues ALA, 5 particles each` for `residue('ALA')`, `8 × 2: (N, CA), (CA, C), …` for a residue's bonds. A literal is shown through what it selects: `'ALA'` in `residue('ALA')` is those residues, `'CB'` in `rs['CB']` or `rs.particle('CB')` those particles, `5` in `within(5, of=x)` what is within, `'O'` in `rs[['N', 'CA', 'C', 'O']]` the O of every set selected, and `'GLY'` in `residue(['ALA', 'GLY'])` the residues named GLY: the selection as if the list held that item alone. The list itself, `[0, 1, 2]` in `particle[[0, 1, 2]]`, is the whole selection. The type shown is the literal's own. A literal anywhere else, `90` in `percentile(x, 90)`, is itself.
- Beside its value, hover plots what has a shape other than space. A builtin may say how what it gives is plotted, as it is and through names and returns: `backbone_angles` as three populations on one circle, phi, psi and omega; `contacts` as a heatmap of its sets; `histogram` and `rdf` as bins over their range. Anything else by its shape: an array of numbers of one dimension as the population of that frame, binned, over its period when it has one; a matrix whose two dimensions both run over selections as a heatmap. Truths of one dimension, a number, sets and an array of components no builtin names are not plotted. Any operation on a builtin's value leaves its way behind, so `backbone_angles(r)[:, 0]` is one population.

```python
# on P
ca     = particle(name='CA')                         # -> set, static
ends   = distance(ca[0], ca[14])                       # -> float Å, frame: single particles are points
rg     = gyration(particle)                          # -> float Å, frame
mean_e = mean(ends, axis='frame')                      # -> float Å, trajectory
sm     = smooth(ends, 5)                               # -> float Å, trajectory, per frame
hist   = histogram(ends, axis='frame', bins=32, range=(0.0, 50.0))   # -> float[32], trajectory
first  = at(ends, frame=0)                             # -> float Å, static: read from frame 0 before the other frames
drift  = ends - first                                  # -> float Å, frame
same   = at(ca, frame=0)                               # warning W0409 -> set, static: a set is the same particles in every frame; at(ca.xyz, frame=0)
m_now  = mean(ends)                                    # warning W0410 -> float Å, frame: ends itself; mean(ends, axis='frame') is over the frames
dev    = ends - mean_e                                 # -> float Å, trajectory, per frame, pass 2
near   = residue(within(4.0, of=residue[0]))        # -> set[?], frame: published as a recipe, evaluated per frame
n_near = len(near)                                     # -> int, frame
d_near = distance(near.com, ca[0])                     # warning W0401 -> float[?] Å, frame: not published, as its length changes; no error
_d     = distance(near.com, ca[0])                     # -> float[?] Å, frame: the _ says so itself
d_min  = min(d_near)                                   # warning W0405 -> float Å | missing, frame: reduced, so it is a series
```

## Selectors, keywords and scope

A selector names a way of cutting a system into units: particles, residues, parts, polymers, molecules, chains, rings, fragments, groups. They are ranges on different scales, and none is nested in another by rule. A residue is the data's: the particles it files under one name and number. A part is a piece of a molecule by its bonds: one segment of a polymer strand, one glycan tree, one ligand, one lipid, one ion or one water. A strand goes on over a gap, residues missing between two that the bonds do not join, as two parts, its segments, and ends where the chemistry says it does; `polymer` is the strand whole. A molecule is what the bonds hold together, and with a topology it is the topology's molecule, so a glycoprotein is one molecule of several parts. A chain is the author's chain id, a label that the data files residues under, and it is never inferred: where the data gives no chain ids, as in a GRO file or a PDB file written by a simulation, the system has no chains, and a strand is found as a part. A ring or a fragment may cross from one residue into the next, a molecule may hold residues of two chains, and a group holds whatever it was given. So no selector assumes that one kind of unit lies within another: wherever two kinds meet, as in `residue(s)`, `s.residue` or `part(chain='A')`, what counts is the particles they share.

`particle()` returns one set; the grouping selectors return one set per unit. A selector written without parentheses means all its units, and every selector searches its scope. A selector meets a set in two ways, which differ at the edges of the set: `residue(s)` is every residue that shares a particle with `s`, whole, and `s.residue` is every residue that shares a particle with `s`, each cut to the particles it shares. The second is the selector with `s` as its scope, and that is all a dot means: `s.residue(...)[i]` is `residue(scope=s, ...)[i]`. See Scope.

Names are singular, as every function's is, whatever the shape of what they give: the type says that, `particle()` one set and `residue()` one per residue. `atom` and `bead` are `particle` narrowed to a kind, not other names for it, so positions count within them: `atom[i]` is the i-th atom, which is `particle[i]` only where no bead or virtual site comes before it, and a number from another tool, which counts every particle, is a position in `particle`. Where a system holds both, `atom(name='C1')` and `bead(name='C1')` pick different particles. A bare number is not a selector argument (E0205), since it says neither which count it is in nor where that starts: `residue(id=5)` is the file's residue 5, in every chain that has one, and `residue[4]` the fifth residue, v1's `residue(5)`.

| Selector | Returns | One unit is |
| --- | --- | --- |
| `particle(...)` | `set` | an atom, a bead or a virtual site; given sets or arrays of sets, it merges them |
| `atom(...)`, `bead(...)` | `set` | `particle(kind='atom')`, `particle(kind='bead')` |
| `residue(...)` | `set[n]`, one per residue | a residue |
| `part(...)` | `set[n]`, one per part | a piece of a molecule by its bonds: a segment of a polymer strand, a glycan tree, a ligand, a lipid, an ion or a water. A strand broken by residues missing from a crystal structure is a part on either side of the break |
| `polymer(...)` | `set[n]`, one per strand | a polymer strand whole: its segments, the parts of a peptide, a nucleic acid or another polymer joined over the breaks of its chain. Its own name as `atom` is `particle`'s, so positions count among strands: `polymer[1]` is the second strand where `part[1]` may be a segment or a ligand. Where a chain is a label of the data, a strand is the structure |
| `tail(...)` | `set[n]`, one per tail | a tail of a lipid: an acyl, alkyl or sphingoid chain, or the ring skeleton of a sterol, with its branches and hydrogens; labelled by its number in its lipid, `tail2/DPPC1` |
| `head(...)` | `set[n]`, one per head | a head of a lipid: a connected part of what is not a tail, with its hydrogens; a lipid has one, a bolalipid two. `particle(head) or particle(tail)` is every lipid whose anatomy is known, which a lipid by name in a system without bonds is not. Labelled `head1/DPPC1` |
| `ring(...)` | `set[n]`, one per ring | a ring of the bonds, 3 to 7 atoms, the smallest rings: naphthalene has two. Fused rings share particles. Labelled by its number in the residue it starts in, `ring2/TRP5` |
| `fragment(...)` | `set[n]`, one per fragment | a chemical piece of a molecule, by its name: a ring system (`phenyl`, `indolyl`), a functional group (`carboxylate`, `hydroxyl`), a piece of a backbone (`peptide`, `alpha carbon`, `ribose`), an alkyl or a linker (`methyl`, `C3 linker`), a lipid tail; every atom is in one. Fragments are no level of residues: a peptide group is the C and O of one residue and the N of the next. Labelled by its name and the residue its first particle is in, `phenyl/TYR24/A`. See Fragments |
| `molecule(...)` | `set[n]`, one per molecule | what the bonds hold together, or a topology's molecule |
| `chain(...)` | `set[n]`, one per chain; `set` by one id | everything filed under one author chain id: `chain('A')` is one set; E0207 where the data gives none |
| `group(...)` | `set[n]`, one per group; `set` by one name | a named set of particles: the index groups of a GROMACS tpr or .ndx file, and the user's own. Groups are no level of the structure: one holds any particles, and groups overlap. See Groups |

### Keywords

| Selector | Keyword | Matches | Value |
| --- | --- | --- | --- |
| `particle` | `name` | the atom or bead name | a glob (see below), or a list |
|  | `serial` | the serial number in the file; see below | int, `a..b` or a list |
|  | `element` | the element | string or list |
|  | `kind` | atom, bead or virtual | string or list |
|  | `type` | the force field's type, as a topology gives it; see Force-field types | a glob, or a list |
|  | `resid` | the number of its residue in the file | int, `a..b` or a list |
|  | `resname` | the name of its residue | a glob, or a list |
|  | `chain` | the author id of its chain | string or list |
|  | `role` | its roles: backbone, main, side, base, sugar, terminus, n\_terminus, c\_terminus, 5\_terminus, 3\_terminus, qm; see Roles | string or list |
|  | `hybridization` | sp, sp2 or sp3, as perceived from the bonds; a hydrogen or a metal has none | string or list |
|  | `aromatic` | in an aromatic ring | True or False |
|  | `metallic` | of a metallic phase: an atom of a metallic bond | True or False |
|  | `hydrogens` | the hydrogens attached, explicit and implicit | int, `a..b` or a list |
|  | `formal_charge` | its formal charge | int, `a..b` or a list |
| `residue` | `id` | the sequence number in the file | int, `a..b` or a list |
|  | `name` | the residue name | a glob, or a list |
|  | `kind` | amino\_acid, nucleotide, water, ion, lipid, other | string or list |
|  | `chain` | the author id of its chain | string or list |
|  | `role` | its ends: n\_terminus, c\_terminus, 5\_terminus, 3\_terminus, terminus; see Roles | string or list |
|  | `gap` | a break of its chain right before or after it: before, after; see Roles | string or list |
|  | `resolved` | an amino acid or a nucleotide whose backbone was found, its atoms of their roles; any other residue is neither True nor False | True or False |
|  | `ss` | its secondary structure in the frame, by DSSP: helix\_alpha, helix\_310, helix\_pi, sheet, bridge, turn, bend, coil, and helix any of the three helices; see Roles. A selection by it is made per frame | string or list |
| `part` | `name` | the description of its type: the file's, as an mmCIF entity's, else what it is, the kind of a polymer or water and the residue names of anything else, such as GTP or NAG-NAG | a glob, or a list |
|  | `kind` | polymer, peptide, nucleic, dna, rna, glycan, ligand, lipid, ion, water; see below | string or list |
|  | `chain` | an author chain id any of its residues is filed under | string or list |
| `polymer` | `name` | as a part's | a glob, or a list |
|  | `kind` | polymer, peptide, nucleic, dna, rna | string or list |
|  | `chain` | an author chain id any of its residues is filed under | string or list |
| `ring` | `kind` | its tags: aromatic (every bond), hetero (an atom other than C), fused (a bond shared with another ring), fused\_aromatic (an aromatic ring of a fused aromatic system, a bond shared with another aromatic ring: naphthalene, indole, a purine), sugar (a furanose or pyranose). An aliphatic ring is `not 'aromatic'`, a heteroaromatic one `'hetero' and 'aromatic'` | string or list |
|  | `size` | the number of atoms | int, `a..b` or a list |
|  | `pucker` | the kind of its conformation in the frame: planar, chair, boat, skew, half\_chair, envelope, twist; a ring of 5 or 6 atoms has one, under 0.1 Å of amplitude planar. A selection by it is made per frame | string or list |
| `molecule` | `name` | the name of its molecule type: the topology's, else what its parts are, such as peptide, GTP or water | a glob, or a list |
|  | `chain` | an author chain id any of its residues is filed under | string or list |
| `chain` | `id` | the author chain id | string or list |
| `group` | `name` | the group's name | a glob, or a list |
| `fragment` | `name` | the fragment's name, as a particle's tooltip gives it | a glob, or a list |
|  | `role` | what the simulation used it for, by its mdp option: tc (tc-grps), energy (energygrps), acc, freeze, user1, user2, comm (comm-grps), compressed-x, orire-fit, qmmm | string or list |
| all of them | `scope` | the set to search instead of the default scope | a set, or `system` |

A particle's serial is the number its file gives it. Where the file gives none, the count continues implicitly, one up from the particle before: a file without serials counts 1, 2, 3, and a file that wraps or stops counting past 99,999, as GRO and plain PDB do, goes on 100000, 100001. So serials are unique, and in a file that skips records, such as T, which keeps only the first alternate location, they are still the numbers on its lines. mdlib stores them only where they cannot be derived from the position plus a constant. Selecting by serial is not supported yet, as mdlib keeps no serials: it is E0801, and a particle is selected by its position, `particle[i]`, until it does.

A list means any of its values, and separate keywords must all hold. `element` ignores case, so `'MG'`, `'Mg'` and `'mg'` are magnesium; names and ids do not.

A glob is a pattern as Python's `fnmatch` writes it, and as MDAnalysis matches names: `*` is any run of characters, `?` any one, and brackets one character of a set, `[abc]`, with ranges, `[0-9]`, or of none of it, `[!abc]`. Within brackets `*` and `?` are themselves, so `[*]` is a literal star: `'C*'` is every name that starts with C, and `'C[*]'` only `C*`, an AMBER type and an old PDB's name for a primed atom. A `[` that no `]` closes is itself, and a literal `[` is `[[]`. Case matters.

```python
# on P
hb     = count(particle(name='HB[123]'))                   # -> 45: the methyl hydrogens of fifteen alanines
hb_x   = count(particle(name='HB[!1]'))                    # -> 30
```

```python
# on T
gl     = len(residue(name='GL[NUY]'))                       # -> 159: GLN, GLU and GLY
```

### Values with and, or and not

A keyword's value stands for the values it accepts, and `or`, `and` and `not` combine values as they combine sets: `or` is any of them, so `'sp' or 'sp2'` is the list `['sp', 'sp2']`, `and` all of them, and `not` the others. Values are quoted strings, as Python writes options, also where a keyword has a fixed set of them; a glob is a value too, so `name='C*' and not 'CA'` is every carbon but the alpha carbons. Precedence is Python's: `not` binds tighter than `and`, and `and` than `or`.

`not` takes the complement among the values of what has the property at all, never within the scope: `chain=not 'A'` is the other chains, and not also what the data files under no chain, and `hybridization=not 'sp3'` is the sp and sp2 atoms, never a hydrogen, which has no hybridization. The complement within the scope is the set operation, `not atom(hybridization='sp3')`, which holds the hydrogens. A property of several values, as a ring's kinds, takes `and` as all of them: `ring(kind='hetero' and 'aromatic')` is the rings that are both, as `'heteroaromatic'` says it, and `ring(kind=not 'aromatic')` the aliphatic ones. A property of one value matches no `and` of two: `atom(hybridization='sp' and 'sp3')` matches nothing (W0601).

The values are fixed when compiling, and what they accept is resolved then; a selection made per frame, within a scope that changes per frame, matches each unit by it as one made when compiling does. Outside a keyword's value, strings have no `and` or `or` (E0319), and `and` and `or` over sets are their intersection and union, as `scope=a or b` takes them.

```python
# on T
not_w  = residue(kind=not 'water')                     # -> set[872]: 880 less the eight waters
ab     = residue(chain=not 'C', kind='amino_acid')     # -> set[865]: chain C is VLB alone
lig    = residue(name=not 'SO4' and not 'HOH', kind='other')   # -> set[3]: GTP, GDP and VLB; MG is an ion
lig2   = residue(name=not ('SO4' or 'HOH'), kind='other')      # -> set[3]: the same, as Python groups it
c_nca  = count(particle(name='C*' and not 'CA', chain='A'))    # -> 1726
r_ends = residue(id=1..10 or 430..440, chain='A')      # -> set[21]
het    = ring(kind='hetero' and 'aromatic')            # -> set[n]
ali    = ring(kind=not 'aromatic')                     # -> set[n]
no_hyb = count(atom(hybridization='sp' and 'sp3'))     # warning W0601 -> 0: an atom has one hybridization
near_c = residue(within(5.0, of=particle(resname='GTP')), role='terminus' and not 'n_terminus')   # -> set[?], frame
str_or = 'sp' or 'sp3'                                 # error E0319: strings have no or outside a keyword's value
```

### Roles

A particle's roles are what it is to its strand and its simulation, several to a particle, so `role=` takes `and` as all of them. `'backbone'` is what a strand runs through, the least that its secondary structure and geometry are derived from: N, CA and C of an amino acid, as GROMACS's Backbone group has it (VMD, MDAnalysis and PyMOL add the carbonyl O, which has no role here), and P, O5', C5', C4', C3' and O3' of a nucleotide. `'main'` is the backbone and what of its residue hangs off it that is no side: an amino acid's main chain as GROMACS's MainChain has it, N, CA, C, O and the C-terminal oxygens, with the hydrogens on them, H, HA and the N-terminal ones; a nucleotide's sugar-phosphate chain with its phosphate oxygens and the hydrogens of its terminal hydroxyls. `'side'` is an amino acid's side chain, from CB outwards, and a nucleotide's nucleoside, its sugar and base, with their hydrogens and a ribose's O2'. HA is no part of the side, though GROMACS's SideChain, every atom of the protein but its main chain, holds it: it is on CA, and a hydrogen goes with its atom. A nucleotide's levels nest, the nucleoside over its base, so `'base'` and `'sugar'` split its side finer; the sugar's C3' and C4' are its backbone too, and `role='side' and not 'backbone'` is what of it is off the chain. `'n_terminus'` and `'c_terminus'` are the end groups of a peptide strand, `'5_terminus'` and `'3_terminus'` those of a nucleic acid, and `'terminus'` either end of any strand. `'qm'` is the QM region the data gives, as `group(role='qmmm')` is the group of it in a GROMACS run. Every particle has its roles, none for most of a solvent, so `role=not 'qm'` is the MM part, waters included. Roles come from the bonds, also for the beads of the coarse-grained types mdlib knows, so `role=` holds for beads too.

```python
# on T
side_a = count(particle(role='side', chain='A'))           # -> 1661
sc_a   = count(sidechain and particle(chain='A'))          # -> 1661: the same, as other tools name it
bb_a   = count(particle(role='backbone', chain='A'))       # -> 1299: N, CA and C of 433 amino acids
ends   = count(particle(role='terminus'))                  # -> 6
qm     = count(particle(role='qm'))                        # warning W0601 -> 0: T has no QM region
mm     = count(particle(role=not 'qm'))                    # -> 6927: every particle
sc_r   = particle(role='sidechain')                        # error E0206: the roles are backbone, side, base, sugar, ...
```

```python
# on P
n_end  = count(atom(role='n_terminus'))                    # -> 4: N and its three hydrogens
c_end  = count(atom(role='c_terminus'))                    # -> 3
ends   = count(atom(role='terminus'))                      # -> 7
bb_n   = count(atom(role='backbone' and 'n_terminus'))     # -> 1: the N
main   = count(atom(role='main'))                          # -> 93: N, CA, C, O and OXT, with H, HA and the N-terminal hydrogens
whole  = count(atom(role='main' or 'side'))                # -> 153: every atom, as P has no caps
both   = count(atom(role='main' and 'side'))               # warning W0601 -> 0: an amino acid's side starts at CB
end_5  = count(atom(role='5_terminus'))                    # warning W0601 -> 0: P is a peptide
```

A residue's roles are its ends, the residues with a free end of a strand: `'n_terminus'` and `'c_terminus'` an amino acid's free amino and carboxyl ends, `'5_terminus'` and `'3_terminus'` a nucleotide's free 5' and 3' ends, `'terminus'` either. A strand that goes on over a gap, residues missing from the file between two that the bonds do not join (the numbering skips them, and the two ends are within their reach), has no end there: the residues on either side have a `gap=`, `'before'` the first after it and `'after'` the last before it. `resolved=False` is an amino acid or a nucleotide known by its name whose backbone was not found, as of a residue the file holds a few atoms of; its particles have none of the roles above. These are what viamd's tooltip of a residue lists, as a script writes them.

A residue of a protein backbone has its secondary structure in each frame, as DSSP assigns it from the frame's coordinates (md\_dssp\_compute): `'helix_alpha'`, `'helix_310'` and `'helix_pi'` the helices, `'sheet'` a strand of a ladder and `'bridge'` an isolated bridge, `'turn'`, `'bend'` and `'coil'` the rest. `'helix'` is any of the three helices, as `'covalent'` is a group of bonds, so `ss='helix' and not 'helix_pi'` is the alpha and 3-10 helices. A residue of no protein backbone, a water or a nucleotide, has none, so `ss=not 'helix'` never reaches it. The words are DSSP's states by name, not its letters. viamd's tooltip of a residue shows its `ss` of the coordinates shown, and the state the cartoon draws where that differs, as the cartoon smooths the states over frames.

```python
# on T
ends   = residue(role='terminus')                          # -> set[4]: two strands, two ends each
n_ends = residue(role='n_terminus')                        # -> set[2]
gap_b  = residue(gap='before')                             # -> set[1]: chain A's strand goes on over its gap
sides  = residue(gap='before' or 'after')                  # -> set[2]: the residues on either side of it
whole  = count(residue(resolved=True))                     # -> 865: every amino acid
part_r = residue(resolved=False)                           # warning W0601: T has no unresolved residue
bb_r   = residue(role='backbone')                          # error E0206: a residue's roles are its ends
hel    = residue(ss='helix', chain='A')                    # -> set[?], frame: by DSSP of the frame
n_hel  = len(residue(ss='helix_alpha' or 'helix_310'))     # -> int, frame
beta   = residue(ss=['sheet', 'bridge'])                   # -> set[?], frame
ss_h   = residue(ss='H')                                   # error E0206: the states by name, as helix_alpha
```

### Chemistry

A particle's chemistry is what mdlib perceives from the bonds: each atom's hybridization, whether it is aromatic, the hydrogens it carries and its formal charge, and the metallic phases from the metallic bonds. Only an atom has chemistry, so none of these keywords matches a bead or a virtual site, also under `not`; a hybridization is perceived for a heavy atom of the bonds, so a hydrogen or a metal has none, and its count of hydrogens is the explicit ones plus those a file without hydrogens implies, as T's are. viamd's tooltip of an atom lists the same keywords with the values it has, as a script writes them.

```python
# on T
sp2_c  = count(atom(element='C', hybridization='sp2', chain='A'))    # -> 846
aro    = count(atom(aromatic=True, chain='A'))                       # -> 338
aro_n  = count(atom(aromatic=True, element='N'))                     # -> 63
po4_o  = count(atom(formal_charge=-1, resname='GTP'))                # -> 4: the triphosphate's charged oxygens
ch3    = count(atom(element='C', hydrogens=3, chain='A'))            # -> 258: implied, as T has no hydrogens
metal  = count(atom(metallic=True))                                  # warning W0601 -> 0: T has no metallic phase
hyb_x  = atom(hybridization='sp4')                                   # error E0206: the hybridizations are sp, sp2 and sp3
aro_s  = atom(aromatic='yes')                                        # error E0206: True or False
```

```python
# on P
csp3   = count(atom(element='C', hybridization='sp3'))     # -> 30: CA and CB of each alanine
csp2   = count(atom(element='C', hybridization=not 'sp3')) # -> 15: the carbonyl carbons
h_none = count(atom(element='H', hybridization=not 'sp3')) # warning W0601 -> 0: a hydrogen has no hybridization
no_h   = count(atom(hydrogens=0))                          # -> 108: the 77 hydrogens, 16 oxygens and 15 carbonyl carbons
nh3    = count(atom(element='N', hydrogens=3))             # -> 1: the N-terminus
q      = count(atom(formal_charge=not 0))                  # -> 2: the N-terminal N+ and a C-terminal O-
n_pos  = count(atom(formal_charge=+1))                    # -> 1: +1 as the tooltip writes it
hyb    = hybridization(particle)                          # -> str[153]
k      = kind(particle)                                   # -> str[153]
q_net  = sum(formal_charge(particle))                     # -> 0: the two charges cancel
sp2    = particle[hybridization(particle) == 'sp2']       # -> set
aro    = aromatic(particle)                               # -> bool[153]
h_c    = sum(hydrogens(atom(element='C')))                # -> 60: CA's one and CB's three, of fifteen alanines
```

### Force-field types

A particle's type is the force field's name for it, as the topology gives it: `CT` or `opls_135` for an atom, a Martini bead type such as `Q5` or `TN0` for a bead, `MW` for TIP4P's virtual site. Only a topology gives types, a .tpr, a .top or a LAMMPS data file, and none is ever inferred, so on data from a PDB, GRO or mmCIF file alone `type=` and `type(s)` are E0208: select by `name=` and `element=` instead, or by the chemistry, which says what an atom type encodes (AMBER's `CT` is an sp3 carbon). A type is no name: AMBER's `CA` is an aromatic carbon, and the atom named CA, the alpha carbon, has type `CT`. Nor is it an element: an atom's type is finer, with its hybridization and surroundings in it, and a bead has no element, so its type is the one identity it has; a Martini nucleotide's beads are named SC1 to SC4 in every base, and their types tell the bases apart. `type=` matches as `name=` does, a glob, so `'C*'` is every type that starts with C, AMBER's `C*` among them, and `'C[*]'` that one alone. `not` is among the particles that have a type. viamd's tooltip shows a particle's type as a script writes it.

```python
# on T
ct     = particle(type='CT')                               # error E0208: T gives no force-field types
t      = type(particle)                                    # error E0208
```

A part's name is what its type is, the file's description where it gives one, as an mmCIF entity's `pdbx_description`; else mdlib names it, a strand and water by its kind as `kind=` spells it, `'dna'`, and anything else by its residue names, so a PDB file's GTP is `part('GTP')`. The kinds of a part: `polymer` is any polymer strand, `peptide`, `nucleic`, `dna` and `rna` the strands of those kinds (`nucleic` is DNA, RNA or a hybrid), and `glycan` a tree of saccharides or one sugar. A part that is no polymer is a `lipid` when its residues are lipids, an `ion` when it is one ion, a `water`, or else a `ligand`. A molecule has no kind of its own, since a glycoprotein holds a strand and its glycans: select the parts, and `molecule(part(kind='peptide'))` gives the molecules they are in.

### Fragments

A fragment is a piece of a molecule that a chemist would name: the level at which one says where a charge, an excitation or a contact sits, the phenyl of TYR24. mdlib finds them from the bonds, their orders and the rings (md_fragment.h), and every atom with an element is in exactly one, its hydrogens with it. They are selected by name; what kind of piece a fragment is follows from what it holds, so it is selected with the sets that say so: `fragment(backbone)` is the pieces of the backbones, as every fragment holding a backbone atom is one; `fragment(ring)` holds a ring atom, the ring systems with what of a ring the backbone or a linker took, as proline's; `tail()` is the lipid tails. A fragment may span residues, so `residue('TYR')[0].fragment` is the fragments with a particle in that residue, with the particles they share with it, the peptide groups on either side included.

```python
# on T
phe    = fragment('phenyl')                                # -> set[75]: of every phenylalanine and tyrosine
aro    = len(residue(name='PHE' or 'TYR'))                 # -> 76: TYR283 of chain B ends at CB in the file, so has no ring
first  = label(fragment('phenyl'))[0]                      # -> 'phenyl/TYR24/A'
gtp    = label(fragment(particle(resname='GTP')))          # -> str[7]: triphosphate, methylene, oxolanyl, ...
kinds  = fragment(kind='ring')                             # error E0202: fragments take name and scope
```

```python
# on P
pieces = len(fragment)                                     # -> 46
bb     = len(fragment(backbone))                           # -> 31: the ammonium, 15 alpha carbons, 14 peptides and the carboxylate
me     = len(fragment('methyl'))                           # -> 15
ends   = label(fragment('ammonium' or 'carboxylate'))     # -> str[2]
```

### Positional arguments

1. At most one, written first (E0203).
2. A set or an array of sets, bonds included: `particle()` merges their particles; a grouping selector keeps the units that contain any of them, whole within the scope.
3. A string is the name, as a glob. For `chain` it is the author id.
4. A number, a range or a list of numbers is E0205: it says neither which count it is in nor where that starts. The file's numbers are keywords, `residue(id=5)`, and positions are subscripts, `residue[4]`.
5. A positional value the selector does not take, such as a string for `part` or an int for `chain`, is E0205.

### Groups

A group is a named set of particles that the data or the user gives rather than the structure: a GROMACS index group, from the tpr of a run (the groups the mdp named) or from an .ndx file, or a selection the user stored. A group may hold whole molecules, parts of residues or particles scattered over the system, and groups overlap; `group` keeps them as they are, so it is the selector to reach for when a set was defined for the simulation, or by hand, and is to be analyzed as such.

- `group('SOL')` is the group of that name, one `set`: a name is the handle on a set. Where several groups share the name it is the particles of all of them; each role of a tpr leaves the particles it did not name in a group `rest` of its own, so `group('rest', role='tc')` picks one. A name need not be one a script could bind: `group('Protein-H')`.
- A pattern or several names give a set per group: `group('Prot*')`, `group(name=['Protein', 'SOL'])`. `group` alone is every group, in the order they were read.
- `role=` keeps the groups the simulation used for that: `group(role='energy')` is the energy groups in the order of `energygrps`, which is the order an energy file names their pairs in (`Coul-SR:Protein-SOL`). Where `role=` names one role, the groups come in its order.
- `group(s)` is the groups that hold any particle of `s`, whole; `s.group` is each group cut to `s`, as for any selector.
- An index file says what groups are, not what they were used for: its groups have no role. One read both from a tpr and from its index file is one group.

```python
# on a run of a tpr with energygrps = Protein SOL and tc-grps = Protein Non-Protein
eg   = group(role='energy')                            # -> set[n]: Protein, then SOL
prot = group('Protein')                                # -> set: one group, with both roles
d    = distance(eg[0], eg[1], between='closest')       # -> float Å, frame: the closest approach of the two
lys  = group('Protein').residue(name='LYS')            # -> set[n]: the lysines within the group, each cut to it
```

### Predefined names

`protein`, `nucleic`, `water`, `ion`, `lipid`, `backbone`, `sidechain`, `nucleobase` and `nucleoside` are sets: `protein` is the particles of the peptide parts, with their caps and the modified residues bonded into them, `nucleic` those of the nucleic acid parts, and `water`, `ion` and `lipid` those of the parts of that kind. `backbone` is N, CA and C of the amino acids and the sugar-phosphate chain of the nucleotides, `sidechain` an amino acid's atoms from CB outwards, `nucleobase` the base of a nucleotide and `nucleoside` its sugar and base: shortcuts for roles, as other tools name them (see Roles), `backbone` being `particle(role='backbone')`, `sidechain` the amino acids' share of `particle(role='side')`, `nucleobase` `particle(role='base')` and `nucleoside` the nucleotides' share of `particle(role='side')`. A lipid's anatomy is units, not kinds, since a lipid has two tails or, a bolalipid, two heads: `head` and `tail` are selectors, and `particle(head)` and `particle(tail)` all of them as one set. `system` is every particle, whatever the scope; `system('name')` names another loaded system once viamd holds several.

### Scope

- In a script the scope is the system. In a filter it is the set viamd evaluates it within: a representation group, or one reference structure of a density volume.
- Positions count from the scope's start; ids are kept. The scope is all there is, so a unit partly inside it appears with only its particles inside.
- A selector meets a set in two ways. `residue(s)`, with the set as its positional argument, is every residue that shares a particle with `s`, whole within the scope: `residue(within(5.0, of=lig))` is the whole residues near the ligand. `s.residue`, the selector after a dot, is the same residues, each cut to the particles it shares with `s`: `protein.residue` is the protein's residues, and `s.residue[0]` the first of them. Neither asks whether residues lie within `s` or `s` within residues: only what they share. `particle(s)` and `s.particle` are both `s`.
- The dot is the keyword `scope=`, and nothing else: `s.residue` is `residue(scope=s)`, `s.residue('HIS')` is `residue(scope=s, name='HIS')`, and a subscript after either picks among those units, so `s.residue('HIS')[0]` is the first HIS within `s`. The keyword is there for a filter, whose scope is its representation group, to reach outside it with `scope=system`, and for a def that is handed its scope as an argument; written with the dot, a call takes no `scope=` (E0202). Spatial selectors search the scope, but their points may lie outside it. On an array of sets the dot is the same of each set; see Indexing.
- Scopes nest. A scope that changes per frame makes everything evaluated within it frame stage.

```python
# on T
n_all  = len(residue)                                # -> 880: 442 in A, 437 in B, 1 in C
ch     = chain                                       # -> set[3]
a      = chain('A')                                  # -> set: every particle filed under chain A
pa     = particle(chain='A')                         # -> set
n_gtp  = count(particle(resname='GTP'))              # -> 32
l_gtp  = len(particle(resname='GTP'))                # error E0313: one set has no dimension; its particles are count(...)
both   = residue(id=501)                                # -> set[2]: GTP in A, GDP in B; the shape shows it
p501   = particle(resid=501)                         # warning W0602: the merge would hide two chains
wat    = residue(kind='water')                       # -> set[8]
so4    = residue('SO4')                              # -> set[3]
n_part = len(part)                                   # -> 18: two strands in three segments, six ligands, one ion, eight waters
str_   = part(kind='polymer')                        # -> set[3]: the segments; chain A's strand is two over its gap
strand = polymer                                     # -> set[2]: the strands whole, each its segments
sb     = polymer(chain='B')                          # -> set[1]
second = polymer[1]                                  # -> set: chain B's strand; part[1] is chain A's second segment
not_p  = polymer(kind='ligand')                      # error E0206: a ligand is not a polymer
aro    = ring(kind='aromatic')                       # -> set[n]
pl     = planarity(aro)                              # -> float[n] Å, frame: how far each is from flat, RMS
q, th, ph = pucker(ring(kind='sugar'))               # -> float[2] Å and float[2] ° and float[2] °, frame: the riboses of GTP and GDP
p, tau = pseudorotation(ring(kind='sugar'))          # -> float[2] ° and float[2] °, frame
q_pro, _t, ph_pro = pucker(ring(particle(resname='PRO')))   # -> float[40] Å and float[40] ° and float[40] °, frame: theta missing, five atoms
puck   = ring(pucker='envelope' or 'twist')          # -> set[?], frame: the five-membered rings that pucker
flat_r = ring(pucker='planar', kind=not 'aromatic')  # -> set[?], frame
bad_p  = pucker(residue('PRO'))                      # error E0313: a ring's pucker; pucker(ring(residue('PRO')))
phe0   = residue('PHE')[0].ring                      # -> set[1]: its benzene ring
trp    = ring(particle(resname='TRP'))               # -> set[16]: eight TRP, two fused rings each
whole  = residue(particle(name='CA', chain='A'))     # -> set[433]: whole residues, one CA each
cut    = particle(name='CA', chain='A').residue      # -> set[433]: the same residues, each clipped to its CA
flat   = ring(kind='flat')                           # error E0206
lig    = part(kind='ligand')                         # -> set[6]: GTP, three SO4, GDP and VLB
so4_p  = part('SO4')                                 # -> set[3]: named by their residues, as T gives no descriptions
pep    = part('peptide')                             # -> set[3]: the segments of the strands by their kind
mol    = molecule(part(kind='peptide'))              # -> set[2]: the molecules the strands are in
n_mol  = len(molecule)                               # -> 17
first5 = residue[0:5]                                # -> set[5]
firstb = particle(chain='B').residue[0]              # -> set: the first residue of chain B
scoped = residue(scope=particle(chain='B'))[0]       # -> set: the same, scope= as a keyword
miss   = particle(name='CA', resid=39, chain='A')    # warning W0601: matches nothing
bad    = chain(name='A')                             # error E0202: chains have no name
two    = residue(protein, 'LYS')                     # error E0203
num    = chain(0)                                    # error E0205: chains take an id string; positions are subscripts
_nearv = residue(within(5.0, of=particle(resname='VLB')))   # -> set[?], frame
```

```python
# on P
strand = part(kind='peptide')                        # -> set[1]: no chain ids, but the strand is a part
first  = polymer[0]                                  # -> set: the strand, by position
n_mol  = len(molecule)                               # -> 1
c      = chain('A')                                  # error E0207: P gives no chain ids; part(kind='peptide') finds its strand
```

```python
# on T, as filters in a representation group whose own filter is
# residue(within(8.0, of=particle(resname='VLB'))): 22 residues and 241 particles,
# twenty amino acids of chain B, GDP and VLB itself
particle(name='CA')                                  # the CAs of the group's twenty amino acids
residue[0]                                           # the group's first residue: residue 11 of chain B
residue(id=177)                                         # chain B's residue 177; chain A's lies outside the group
residue(id=250)                                         # warning W0601: not among this group's 241 particles
within(4.0, of=particle(resid=181, chain='B', scope=system))  # the group's particles near residue 181 of chain B, which lies outside it
```

## Indexing: positions, ids, names, at(), sets as indices, by=

Positions count from 0 and are written as subscripts; ids are the file's numbers and names, written as filter values. A set is also indexed by a particle's name, within each of its units, and a per-particle array by a set.

| Form | Means | Result |
| --- | --- | --- |
| `a[i]`, `a[i:j]`, `a[::2]`, `a[-1]` | positions along the first dimension, half-open, as in NumPy | one element, or a shorter dimension |
| `a[i, j]`, `a[:, 0]`, `a[..., 2]` | positions along several dimensions |  |
| `a[[3, 0, 7]]` | the positions listed, in that order |  |
| `a[:, None]` | a new dimension of 1, for broadcasting |  |
| `a.T` | the dimensions reversed |  |
| `s.xyz` | a set's positions; coordinates themselves on coordinates | `float[n][3]` Å |
| `c.x`, `c.y`, `c.z` | `c.xyz[..., 0]`, `[..., 1]`, `[..., 2]`, on a set or on coordinates |  |
| `s[i]`, `s[i:j]` on a set | its particles by position | a set |
| `s[[1, 0, 2]]` on a set | its particles at those positions, one each, in the order listed, as NumPy gives a list's elements: `angle(particle(chain='A', resid=5)[[1, 0, 2]])` is v1's `angle(2,1,3) in residue(5)`. One set has no order, its particles are in the system's, so `angle` and `dihedral` take the list, not one set; `s[1, 0, 2]` is E0319 with the fix `s[[1, 0, 2]]` | `set[3]` of one particle each |
| `s['CA']` on a set or an array of sets | within each set, its particle of that name: one per set, so a point wherever a point is taken. `angle(rs['N'], rs['CA'], rs['C'])` is the angle in each residue of `rs`, as v1's `angle(...) in residue(...)` by position. `s['CA']` is `s.particle['CA']` written short, as `s[[1, 0, 2]]` is `s.particle[[1, 0, 2]]` | the same shape, a set of one particle per set |
| `s['H*']`, a name with `*` or `?` | within each set, its particles that match | the same shape, a set per set |
| `s[['N', 'CA', 'C']]` | within each set, the particle of each name, stacked along a new last dimension: `angle(rs[['N', 'CA', 'C']])` | the shape and `[3]`, one particle each |
| `s.particle[i]` on a set or an array of sets | within each set, its particle at position i, counted from the end when negative: v1's positions within a structure | the same shape, a set of one particle per set |
| `s.particle[[1, 0, 2]]` | within each set, its particles at those positions, stacked along a new last dimension: `angle(rs.particle[[1, 0, 2]])` is v1's `angle(2,1,3) in residue(...)` for every residue of `rs` | the shape and `[3]`, one particle each |
| `s.atom[i]`, `s.bead[i]` | within each set, its i-th atom or bead, counted among those alone | the same shape, a set of one particle per set |
| `s.residue[i]`, and `.ring`, `.part`, `.polymer`, `.molecule`, `.chain`, `.head`, `.tail` | `residue(scope=s)[i]`: of the units of the selector that share particles with the set, the i-th in the system's order, cut to the set. On an array of sets, of each: `chain.residue[[0, -1]]` is the first and last residue of each chain, `residue('PHE').ring[0]` each PHE's ring | on one set a set, or a shorter array; on an array the same shape, a set per set; a list stacks |
| `s.residue('HIS')`, `s.residue('HIS')[i]` | `residue(scope=s, name='HIS')`: the units within the set that the selector with those arguments gives, each cut to the set, and the i-th of them. On an array of sets the units of each differ in number, so only a position stacks, `rs.ring(kind='aromatic')[0]`, the first of each; alone it is E0319 | on one set `set[n]`; on an array with a position the same shape, a set per set |
| `s.particle(element='O')`, and `.atom(...)`, `.bead(...)` | `particle(scope=s, element='O')`: the particles of the set that the selector with those arguments gives, one set. On an array of sets one set per set, which stacks: the particles of each chain's HIS are `chain.particle(resname='HIS')` | the same shape, a set per set |
| `s.residue`, `s.ring`, `s.atom`... alone, on one set | `residue(scope=s)`: every unit of the selector that shares particles with the set, each cut to it: `protein.residue` is the residues of the protein, `chain[0].residue[0:2]` its first two, `residue('PHE')[0].ring` one PHE's ring. On an array of sets it would be ragged, and is E0319 | `set[n]` for a grouping selector, `set` for `.particle`, `.atom` and `.bead`; frame stage when the set is |
| `s[mask]` on a set, with a bool per particle of s | its particles where the mask is true: `particle[particle.z in 20.0..25.0]` is a slab, as v1's `within_z(20:25)` | a set; frame stage when the mask is |
| `at(x, frame=k)`, `at(x, time=t)` | frame k of a frame value, or the frame closest to time t, read once before the other frames | a static value |
| `fl[s]` with a set, `fl` a value per particle | the values of the particles in set s; an intersection | a shorter dimension over those particles |
| `a[mask]` with a bool array matching a's leading dimensions | the entries where the mask is true | a shorter dimension; per frame if the mask is |
| `mean(a, by=g)` | for each set in array g, the reduction of `a[set]` | one value per set in g |
| `label(a, axis=0)` | the labels of a dimension | `str` array |

- An out-of-range position on a static extent is E0304. On a dynamic extent it is R0101 in that frame, and the value is missing there; the compiler says so beforehand with W0405.
- A name picks a particle within each set, so the result keeps the shape and labels of what it subscripts, and works the same on a def's parameter, a set per frame and the sets of a comprehension. A set without a particle of the name, or with two, has an empty set in its place, whose point is missing: `res_a['CB']` is missing for every glycine. When the sets are known when compiling, W0609 counts them; otherwise the run notes it (R0101) where it happens. A name no particle has is W0601, which points a residue's name at `residue('ALA')`: a subscript always names particles. For other keywords, `s and particle(element='O')`.
- A selector gives an array of units, even when one matches, since its shape cannot depend on the data: `residue(id=2)` is `set[1]` (several chains may have a residue 2), so `residue(id=2)[[2, 8, 9]]` picks among residues, and is E0304. Within each, write `residue(id=2).particle[[2, 8, 9]]`; for the one residue itself, `residue(id=2)[0]`, as `residue[2]` is one.
- What a `for` takes follows the type, never how many sets there are: `for r in residue(within(5.0, of=residue[14]))` takes residues in every frame, also one where a single residue is near, since a selector gives an array (`set[?]`). Only one set, with no dimension, gives particles.
- A `for` over one set takes its particles one at a time, as over any set: `for r in residue[2]` gives the particles of that residue, so `r[2]` in it is E0304. Over one residue as an array of one, slice it, `residue[2:3]`; or take its particles at once, `angle(residue[2][[2, 8, 9]])`.
- A list in a subscript stacks: `s[['N', 'CA', 'C']]` by names and `s.particle[[1, 0, 2]]` by positions give one particle per entry along a new last dimension, which `angle`, `dihedral` and `distance` take as their one argument. On one set, `s[[1, 0, 2]]` is the same as `s.particle[[1, 0, 2]]`; `particle(s[[1, 0, 2]])` merges them back into one set. A name in a list has no `*` or `?`.
- A selector after a dot is that selector with the set as its scope: `x.sel(args)[i]` is `sel(scope=x, args)[i]`, whatever `sel` and `x` are. `.particle`, `.atom` and `.bead` give particles, the other selectors the units that share particles with the set, each cut to it. Any selector may follow any set, since no unit is nested in another by rule: `residue.chain[0]` is the chain each residue is filed under, cut to the residue, and `part[1].chain` the chains a part's residues are filed under, which may be two. On an array of sets the dot is the same of each set, and the results must stack: a position does, `rs.residue[0]`; particles do, `rs.particle(element='O')`; the units of each do not, so `rs.residue` and `rs.residue('HIS')` alone are E0319, with `residue(rs)` the residues of them all. Positions count in the system's order, so a particle's position depends on how a force field orders a residue's atoms, which a name does not. A set too short for a position has an empty set in its place, as for a name (W0609). `bond` is no view: a set's bonds are pairs whose number differs from set to set, so `bond(s)` takes one set. VIAL has no other methods, and `s.count` is E0319 with the fix `count(s)`.
- `by=` works with every reduction and is defined as `[f(a[s]) for s in g]`. A group with no values gives a missing value and W0603, which counts them. `a[s]` and `by=` act on the first dimension of `a` that describes particles; an array with no such dimension is E0311.
- `var` and `std` over frames run in one pass, with Welford's algorithm.
- A unit's label is how the data names it: a residue `MET1/A`, or `ALA1` where the data gives no chain ids; a particle `CA/MET1/A`; a chain its id, `A`. A part or a molecule of one residue is labelled as that residue, `GTP501/A`, and a longer one by its kind or its molecule's name and its chain, `peptide/A`, or by its kind and number where there are no chains, `peptide1`.

```python
# on T
res_a = residue(chain='A', kind='amino_acid')        # -> set[433]
r0    = res_a[0]                                       # -> set: MET1/A
name0 = label(res_a)[0]                              # -> 'MET1/A'
last3 = res_a[-3:]                                     # -> set[3]
every = res_a[::2]                                     # -> set[217]
c     = res_a.com                                     # -> float[433][3] Å
x     = c[:, 0]                                        # -> float[433] Å
x2    = c.x                                            # -> float[433] Å: the same
xy    = c.xy                                           # error E0201: no swizzles; c[..., 0:2]
first = particle[0:10]                               # -> set: the first ten particles
out   = res_a[433]                                     # error E0304
_z    = protein.z                                      # -> float[6784] Å: the z of every protein particle
rx    = res_a.xyz                                      # error E0318: 433 residues of 4 to 14 particles
ra    = particle(res_a).xyz                          # -> float[n][3] Å: merged on purpose
z_res = mean(_z, by=residue)                         # warning W0603, W0405 -> float[880] Å | missing: 15 residues have no values
top   = water[water.z > 40.0]                          # -> set, frame: the waters above z = 40 Å in each frame
slab  = particle[particle.z in 20.0..25.0]           # -> set, frame
box   = protein[(protein.x in 20.0..60.0) and (protein.y in 20.0..60.0)]   # -> set, frame
nope  = water[particle.z > 40.0]                     # error E0301: a mask over every particle does not fit the 8 of water
ca    = res_a['CA']                                    # -> set[433]: the CA of each residue
cb    = res_a['CB']                                    # warning W0609 -> set[433] | missing: 30 glycines have none
sc_o  = res_a['O*']                                    # -> set[433]: each residue's oxygens
bend  = angle(res_a[:-2]['CA'], res_a[1:-1]['CA'], res_a[2:]['CA'])   # -> float[431] °, frame: the CA-CA-CA angles
wo    = residue(water)['O']                          # -> set[8]: the O of each water
one_o = water['O']                                     # warning W0609 -> set | missing: water is one set of 8
ends  = chain.residue[[0, -1]]                         # -> set[3][2]: the first and last residue of each chain
nterm = chain[0].residue[0]                            # -> set: MET1/A
rings = residue('PHE').ring[0]                         # -> set[42]: the ring of each PHE
his_a = chain[0].residue('HIS')                        # -> set[13]: the HIS of chain A, residue(scope=chain[0], name='HIS')
his_p = chain.particle(resname='HIS')                  # -> set[3]: the particles of each chain's HIS, one set per chain
his_0 = chain.residue('HIS')[0]                        # warning W0609 -> set[3] | missing: the first HIS of each chain; chain C has none
his_n = chain.residue('HIS')                           # error E0319: the HIS of each chain differ in number; a position picks one of each
in_a  = chain[0].residue                               # -> set[442]: every residue within chain A, residue(scope=chain[0])
two   = chain[0].residue[0:2]                          # -> set[2]: its first two
all_r = chain.residue                                  # error E0319: ragged on an array of sets; residue(chain) is the residues of them all
of_r  = residue.chain[0]                               # -> set[880]: the chain each residue is filed under, cut to the residue
each  = [angle(r[0], r[1], r[2]) for r in res_a[0:3]]  # -> float[3] °, frame: positions within each of three residues
one_r = [angle(r[0], r[1], r[2]) for r in res_a[0]]    # error E0304: a for over one set takes its particles; res_a[0:1] is one residue
```

```python
# on P
_p     = particle.xyz                                # -> float[153][3] Å, frame
fl     = rmsf(particle)                              # -> float[153] Å, trajectory: each particle's fluctuation, every frame fitted on the first
raw    = sqrt(sum(var(_p, axis='frame'), axis=1))     # -> float[153] Å, trajectory: rmsf(particle, superpose=False), written out
cmap   = contacts(residue)                           # -> bool[15][15], frame: surfaces within 1 Å, i±1 and i±2 left out
freq   = mean(contacts(residue), axis='frame')       # -> float[15][15], trajectory: how often each pair is in contact
tight  = contacts(residue, surface_distance=0.4)     # -> bool[15][15], frame: surfaces within 0.4 Å, as ChimeraX's contacts
heavy  = contacts(residue.atom(element=not 'H'), cutoff=4.5)   # -> bool[15][15], frame: heavy atoms' centres within 4.5 Å
two    = contacts(residue, surface_distance=1.0, cutoff=4.5)   # error E0313: surfaces or centres, one of them
deg    = sum(contacts(residue), axis=1)              # -> int[15], frame: each residue's contacts
ends   = contacts(residue[0:3], residue[-3:])        # -> bool[3][3], frame: the first three against the last three
every  = contacts(residue, bond_separation=0)        # -> bool[15][15], frame: neighbours too, through their bonds
ca     = fl[particle(name='CA')]                     # -> float[15] Å
per_r  = mean(fl, by=residue)                        # -> float[15] Å
same   = [mean(fl[r]) for r in residue]              # -> float[15] Å
end0   = at(particle(name='CA').xyz, frame=0)        # -> float[15][3] Å, static
_close = residue[distance(residue.com, residue[0].com) < 6.0]    # -> set[?], frame
rs     = residue[1:6]                                # -> set[5]
nca    = angle(rs['N'], rs['CA'], rs['C'])             # -> float[5] °, frame: N-CA-C in each residue
phi    = dihedral(rs[:-1]['C'], rs[1:]['N'], rs[1:]['CA'], rs[1:]['C'])   # -> float[4] °, frame: across neighbours
bba    = backbone_angles(residue)                    # -> float[15][3] °, frame: φ, ψ, ω; no φ for the first, no ψ, ω for the last
phi2   = backbone_angles(rs)[:, 0]                   # -> float[5] °, frame: φ of residues 2 to 6
bad_bb = backbone_angles(protein)                    # error E0313: a set stands for one residue; backbone_angles(residue(protein))
_nn    = angle(_close['N'], _close['CA'], _close['C'])  # -> float[?] °, frame: of the residues near the first
p1     = rs.particle[1]                              # -> set[5]: the second particle of each residue
v1ang  = angle(rs.particle[[1, 0, 2]])               # -> float[5] °, frame: v1's angle(2,1,3) in residue(2:6)
one    = angle(particle(resid=3)[[1, 0, 2]])         # -> float °, frame: v1's angle(2,1,3) in residue(3)
one2   = angle(particle[1, 0, 2])                    # error E0319: particles in an order are a list, particle[[1, 0, 2]]
one3   = angle(residue[2])                           # error E0313: a set has no order to say which particle is the vertex
nca2   = angle(rs[['N', 'CA', 'C']])                   # -> float[5] °, frame: nca, stacked
nh     = distance(rs[['N', 'H']])                      # -> float[5] Å, frame
bb     = rs[['N', 'CA', 'C']]                          # -> set[5][3]
ox     = rs.particle(element='O')                    # -> set[5]: the oxygens of each residue
far    = rs.particle[10]                             # warning W0609 -> set[5] | missing: a residue has 10 particles
```

## Mapping a def over arrays

A parameter can be annotated with a kind. The kind says how much of an argument one call takes. When an argument has more, the call maps over the extra dimensions on its left and the result gains them. The mapped dimensions of different parameters broadcast as for any function and keep their descriptions, so the result is labelled. This is NumPy's generalized ufunc, and it is how the built-ins already behave: `com` maps over an array of sets, and a `point` parameter broadcasts its leading dimensions.

| Kind | One call takes | Given `set[433]` | Given `float[32][3]` |
| --- | --- | --- | --- |
| `set` | one set | maps over the 433 | E0313 |
| `point` | `float[3]`, or a set known to hold one particle | E0302 | maps over the 32 points |
| `points` | `float[n][3]`, one set as its particles' positions, or one point, `float[3]`, as a group of one | maps over the 433 | one call |
| `float`, `int`, `bool` | one element | E0313 | maps over every dimension |

- An unannotated parameter takes its argument whole, as in Python. When an unannotated argument has a dimension that describes the same units as a mapped one, W0607 suggests the annotation that pairs them.
- Inside the body the mapped dimensions are not visible, so a reduction there reduces only what one call took. An extent that changes from call to call, such as the number of particles in each residue, behaves like `?`: it broadcasts only with itself or 1, and hover shows its range, `float[4..14][3]`. As for `?`, a slice by fixed offsets keeps it related, so `p[1:] - p[:-1]` and `w[:, None] * d` work in the body. What a call gives must not keep such an extent, since the calls' values would not stack into one array (E0318): reduce it in the def.
- A set taken as points that is empty in some frame gives a missing entry, which reductions skip.
- Any other annotation, and a return annotation, is E0312. An int where a point or points are expected is E0302, with the `particle[i]` fix; any other argument that does not fit its kind, such as a float for int, is E0313. `particle(p)`, per-particle properties and shape() keep the identity of p's extents, so the weights in gyration pair with its positions.

```python
# on T
res_a = residue(chain='A', kind='amino_acid')      # -> set[433]
vlb   = particle(resname='VLB')                    # -> set

def n_close(r: set, lig: set, cutoff: float = 4.0):
    """Particle pairs closer than cutoff."""
    return sum(distance(r.xyz[:, None], lig.xyz) < cutoff)

n1  = n_close(res_a, vlb)                            # -> int[433], frame: one count per residue
n2  = n_close(res_a[0], vlb)                         # -> int, frame: one residue, no mapping
cut = full(shape(res_a), 4.0)                        # -> float[433]: one cutoff per residue
n3  = n_close(res_a, vlb, cut)                       # -> int[433], frame: cutoff: float pairs it per residue
rg  = gyration(res_a)                                # -> float[433] Å, frame: points maps over the residues

def steps(r: points):
    return mean(norm(r[1:] - r[:-1]))                # [1:] and [:-1] of an extent that changes from call to call pair

st  = steps(res_a)                                   # -> float[433] Å, frame

def masses(r: points):
    return weight(r, 'mass')

ms  = masses(res_a)                                  # error E0318: 4 to 14 per residue do not stack; reduce them in the def

def in_contact(r: set, lig: set, cutoff=4.0):
    return distance(r, lig, between='closest') < cutoff

c   = in_contact(res_a, vlb, cut)                    # warning W0607 -> bool[433][433]: cutoff is passed whole
```

A def may read another frame with `at()`: what it reads there is computed again from the def's own values at that frame, so a group a call maps over is fitted to its own first frame. A value from outside the def that changes per frame is that frame's, and reading it so is R0103; pass it in.

A parameter's particles are named the same way, so a def picks atoms by name in whatever set it is given:

```python
# on P
def tau(r: set):
    return angle(r['N'], r['CA'], r['C'])

taus = tau(residue[1:-1])                            # -> float[13] °, frame
```

```python
# on P
def drift(r: points):
    return rmsd(r, at(r.xyz, frame=0))

per_res = drift(residue)                             # -> float[15] Å, frame: each residue fitted on its own first frame
```

## The prelude

Functions marked *prelude* in the tables below are written in VIAL and compiled before every script. They are ordinary `def`s: specialized per call and fused like a user's code. The first line of each, its docstring, is what an editor shows of it, as it shows a line of a built-in (`md_vial_doc`). This section is generated from `vial/prelude.vial`, and the examples that use each function elsewhere in this reference are its tests. An error or warning raised inside a prelude function is reported at the user's call and names the function, as “distance: `displacement` needs a point for a; `residue[0]` may hold several particles”.

```python
def distance(a, b=None, between=None):
    """The distance between two points, or with between= the closest or farthest approach of two groups of points."""
    if b is None:
        # One argument: two points stacked along its last dimension, as angle and dihedral take them
        p = a.xyz
        assert shape(p)[-2] == 2, "distance takes two points, or one array of them, float[2][3] or set[2] of single particles"
        r = norm(displacement(p[..., 0, :], p[..., 1, :]))
        return shown(r, line(p[..., 0, :], p[..., 1, :], text=r))
    if between is None:
        r = norm(displacement(a, b))
        return shown(r, line(a, b, text=r))
    return _between(a, b, between)

def _between(a: points, b: points, op):
    assert op in ('closest', 'farthest'), "between= takes 'closest' or 'farthest'"
    pa = a.xyz                                   # one group of points each; maps over arrays of sets
    pb = b.xyz
    d, i, j = closest_pair(pa, pb) if op == 'closest' else farthest_pair(pa, pb)   # i and j only when drawn
    return shown(d, line(pa[i], pb[j], text=d))

def centroid(s):
    """The centre of geometry: com(s, weights=None)."""
    return com(s, weights=None)

def gyration(p: points, weights='mass'):
    """The radius of gyration of a group of points, by mass unless weights= says otherwise."""
    w = weight(p, weights)                       # 'mass', None or one number per point, as everywhere
    c = com(p, weights)
    r = norm(displacement(c, p))                 # minimum image from a periodic-aware centre
    rg = sqrt(sum(w * r**2) / sum(w))
    return shown(rg, sphere(c, rg))

def normal(p: points):
    """The direction of least spread of a group of points: the normal of their plane."""
    c = com(p, weights=None)
    d = displacement(c, p)                       # float[n][3]
    w, v = eigh(d.T @ d)                         # eigenvalues ascending
    n = v[:, 0]                                  # the direction of least spread
    return shown(n, arrow(c, direction=n, length=5.0))

def planarity(p: points):
    """The RMS distance of a group of points from their plane of least spread; 0 for a flat ring."""
    c = com(p, weights=None)
    d = displacement(c, p)                       # float[n][3]
    w, v = eigh(d.T @ d)                         # eigenvalues ascending
    h = d @ v[:, 0]                              # the distances from the plane of least spread
    r = sqrt(mean(h**2))
    return shown(r, arrow(c, direction=v[:, 0], length=5.0))

def shape_weights(p: points, weights='mass'):
    """How linear, planar and isotropic a group of points is: three numbers that sum to 1."""
    w = weight(p, weights)
    c = com(p, weights)
    d = displacement(c, p)                       # minimum image from a periodic-aware centre
    l, v = eigh((d.T * w) @ d / sum(w))          # the gyration tensor: eigenvalues ascending, Å²
    s = [l[2] - l[1], 2 * (l[1] - l[0]), 3 * l[0]] / sum(l)   # linear, planar, isotropic; they sum to 1
    r = sqrt(max(l, 0.0))                        # the spread along each principal axis
    return shown(s, arrow(c, direction=v[:, 2], length=r[2]) + arrow(c, direction=v[:, 1], length=r[1]) + arrow(c, direction=v[:, 0], length=r[0]))

def rmsd(p: points, ref: points, on=None, weights=None, superpose=True):
    """The root mean square deviation of p from ref, after superposing p on ref unless superpose=False."""
    q = fit(p, ref, on=on, weights=weights) if superpose else p
    w = weight(q, weights)
    d2 = norm(q - ref)**2
    return sqrt(sum(w * d2) / sum(w))

def rmsf(p: points, superpose=True):
    """Each particle's root mean square fluctuation about its mean position over the frames."""
    q = fit(p, at(p, frame=0)) if superpose else p   # each frame on the first, so that tumbling is no fluctuation
    return sqrt(sum(var(q, axis='frame'), axis=1))

def previous(x, n=1):
    """x from n frames back; missing in the first n frames."""
    def step(s, v):
        return concatenate((s[1:], v[None]))
    h = fold(step, x, init=[x for _ in range(n + 1)], skip=False)
    return missing_where(frame() < n, h[0])

def cumulative(x, op='sum'):
    """The running sum, min or max of x over the frames."""
    assert op in ('sum', 'min', 'max'), "op= takes 'sum', 'min' or 'max'"
    def step(s, v):
        if op == 'max':
            return max(s, v)
        if op == 'min':
            return min(s, v)
        return s + v
    return fold(step, x, init=zeros_like(x) if op == 'sum' else x)

def ema(x, alpha):
    """The exponential moving average of x over the frames."""
    def step(s, v):
        return s + alpha * (v - s)
    return fold(step, x, init=x)
```

The prelude uses nothing a script cannot, drawing included: `shown` attaches what hover draws, as any def may (see Drawing). `_between` is VIAL; only the search for the closest or farthest pair, `closest_pair` and `farthest_pair`, is built in, since a search that skips pairs is not an equation over arrays. `_between`, `gyration`, `normal`, `shape_weights` and `rmsd` annotate their parameters with kinds, so they map over arrays of sets: `_between` only ever sees one group of points per argument. `_between` calls `norm(displacement())` rather than `distance`, since a cycle of calls is recursion (E0802). `gyration`, `normal` and `shape_weights` measure from `com`, a periodic-aware centre, under the minimum image, so they are right for any group smaller than half the box, whether or not the trajectory was made whole; positions themselves are as the trajectory gives them. A fold's step is a nested `def`, which may read the names of the function around it, as `cumulative`'s reads `op` and `ema`'s reads `alpha`; there is no `lambda`. `atom()` and `bead()` are built-in shorthands for `particle(kind=...)`, since forwarding keywords would need `**kwargs`.

## Built-in functions: geometry and structure

Geometry takes points. A parameter declared `point` or `points`, and `.xyz`, are the only places where a selection turns into coordinates. A set of several particles never quietly becomes one point: write `s.com` or `centroid(s)` for its centre, or `between='closest'` for its closest particles. MDAnalysis, MDTraj and GROMACS also ask for centres explicitly.

Keywords mean the same wherever they appear. `weights=` takes `'mass'`, `None` or one number per point, `float[n]`, in `com`, `gyration`, `rmsd`, `fit`, `sdf` and `density` alike; an array pairs with the points of one set, so it does not go with an array of sets. `match=` says what makes two units the same, in `common` and `mcs`. `text=` labels a drawing, in `line` and `arc`. A keyword VIAL once spelt otherwise, `by=`, `label=` or `weight=`, is E0202 with the fix.

| Parameter kind | Accepts | Becomes |
| --- | --- | --- |
| `point` | a float array whose last dimension is 3, such as `[5.0, 0.0, 2.3]` or `s.com` | itself; leading dimensions broadcast |
| `point` | a set the compiler knows holds one particle, such as `ca[0]` or `particle(name='MG')` | that particle's position |
| `point` | an array of such sets, such as `smiles_atoms(...)[:, 0]` | one position per set |
| `point` | a set that may hold several particles | E0302, with fixes that write `.com` or `between='closest'` |
| `point` | an int | E0302, with a fix that writes `particle[12]` |
| `points` | `float[n][3]` | itself |
| `points` | a set | the positions of its particles; an array of sets maps, one result per set |

### Geometry

| Function | Result | Notes |
| --- | --- | --- |
| `s.xyz` | `float[n][3]` Å | frame stage; n is `count(s)`. On coordinates, a float array whose last dimension is 3, itself. On an array of sets that each hold one particle, one position per set; on other arrays of sets E0318, since their positions do not form one array: `particle(res_a).xyz` merges them, and a def with a `points` parameter maps over them |
| `mass(s)`, `charge(s)`, `element(s)`, `name(s)`, `bfactor(s)` | `float[n]` u, e, Å², or `str[n]` | per-particle properties of a set; static. `bfactor` is the file's, a PDB's or an mmCIF's: missing for an atom it gives none (an mmCIF's `?`), and E0208 where it gives no column, or one where every atom has the same value, which is not kept |
| `kind(s)`, `type(s)`, `hybridization(s)`, `aromatic(s)`, `metallic(s)`, `hydrogens(s)`, `formal_charge(s)` | `str[n]`, `bool[n]` or `int[n]` | the value of each particle for the keyword of `particle` of that name, spelt as the keyword takes it; static. Defined for every particle: what has no such property, a bead's hybridization or a hydrogen's, gives `''`, `False` or `0`; `type` is E0208 where the data gives no types |
| `particle(x)` on an array | `set` | the particles an array's first particle dimension describes, so `mass(particle(fit(s.xyz, ref)))` works after a fit; an array with no such dimension is E0311 |
| `s.com`, `com(s, weights='mass')` | `float[3]` Å | the centre of mass, periodic-aware: the mean of the points placed in the images nearest it, seeded from their circular mean, so for a group smaller than half the cell it is the mean of the group made whole, wherever the trajectory wrapped it; takes a set or points, and maps over arrays of sets. `com(s, weights=None)` is the centre of geometry, `centroid(s)`; `weights=` is as everywhere, below |
| `weight(p, weights='mass')` | `float[n]` | one weight per point of p, as `weights=` means it everywhere: the particles' masses (u) for `'mass'`, ones for None, or the array given. What the prelude's defs weigh with, and a def of your own can |
| `centroid(s)` | `float[3]` Å | prelude: `com(s, weights=None)` |
| `distance(a: point, b: point)` | `float` Å | prelude: `norm(displacement(a, b))`; leading dimensions broadcast. Also takes one argument of two points stacked along its last dimension, `float[2][3]` or `set[2]` of single particles, as `distance(r[['N', 'CA']])`, mapping over the dimensions before them. Drawn as a line labelled with the value |
| `distance(a, b, between='closest')` | `float` Å | prelude: `_between(a: points, b: points)`, which is `min(distance(a.xyz[:, None], b.xyz))` for one group of points each and maps over arrays of sets; `max` for `'farthest'`. A group is one set's particles, positions `float[n][3]`, or one point. Replaces v1's `distance_min`, `distance_max` and `distance_pair`. The pair comes from `closest_pair`, a search that skips most pairs, so no n×m matrix is computed or stored. Drawn as a line between the pair |
| `displacement(a: point, b: point)` | `float[3]` Å | b minus a, minimum image |
| `contacts(a, b=None, surface_distance=1.0, cutoff=None, bond_separation=4)` | `bool`, the dimensions of a then of b | per frame, whether each set of a touches each set of b: a contact map. See Contacts, below |
| `closest_pair(p: points, q: points, distinct=False)` | `(float Å, int, int)` | the shortest distance from a point of p to a point of q under the minimum image, and the two points' indices; built in, with mdlib's distance kernel, which takes p eight points at a time and skips every point of q whose distance from their bounding sphere rules it out, so most pairs are never computed. The distance is the matrix's entry for the pair, the same bits `distance()` gives, and on equal entries the first pair in row order wins, as `argmin` has it: the kernel rounds in another order, so it also collects the pairs within rounding of its own extreme, and those are compared by their entries. `distinct=True` leaves out the pairs of a particle, or a unit such as a residue, with itself, by the dimensions' descriptions; for the nearest other point. The indices are computed only where they are used, as when hover draws the pair. Missing, with W0601, when p or q is empty |
| `farthest_pair(p: points, q: points, distinct=False)` | `(float Å, int, int)` | the longest distance, and its two indices |
| `angle(a, b, c: point)` | `float` ° | also takes one `float[3][3]`, three points as rows; the one-argument form maps over leading dimensions, such as `set[k][3]` from `smiles_atoms` or `rs[['N', 'CA', 'C']]` |
| `dihedral(a, b, c, d: point)` | `float` °, in (−180, 180\] | also takes one `float[4][3]`, or four one-particle sets; the one-argument form maps over leading dimensions, such as `set[k][4]` from `smiles_atoms` or `residue[['N', 'CA', 'CB', 'CG']]`, chi1 of every residue that has a CG |
| `backbone_angles(r: set)` | `float[3]` °, in (−180, 180\] | of the residue each set is in, its φ, ψ and ω, as IUPAC defines them: φ about N–CA (C of the residue before, N, CA, C), ψ about CA–C (N, CA, C, N of the residue after), ω about the peptide bond to the residue after (CA, C, N and CA of it), so a cis peptide bond before a proline is the ω of the residue before it. Maps over an array of sets, `backbone_angles(residue)` is `float[n][3]`; a set within several residues is E0313. Missing where a neighbour is: φ at the start of a strand and after a chain break, ψ and ω at its end and before one, all three for a residue of no protein backbone, as a water, or of a CA trace (md\_backbone\_segment\_dihedrals). viamd's tooltip of a residue shows the same three |
| `gyration(p: points, weights='mass')` | `float` Å | prelude: `sqrt(sum(w * norm(displacement(com(p, weights), p))**2) / sum(w))`, with `w = weight(p, weights)`. Drawn as a sphere of that radius at the centre |
| `normal(p: points)` | `float[3]` | prelude: the direction of least spread, `v[:, 0]` of `eigh(d.T @ d)` with `d = displacement(com(p, weights=None), p)`. Drawn as an arrow from the centre |
| `pucker(r: set)` | `(float Å, float °, float °)` | of the ring each set is, as `ring()` and `.ring` give them, its Cremer–Pople coordinates in the frame (md\_pucker\_ring): the amplitude Q, θ in \[0, 180\] of a ring of six (0 and 180 at the two chairs, 90 at the boats and skews) and the phase φ in \[0, 360). The phases depend on where the ring starts and which way it runs, so they are given only where its chemistry fixes its order, a sugar from the ring O and a proline from N; of a ring such as benzene's, whose order came down to the index of an atom, they are missing and Q alone means something, as the kind of its conformation does (`ring(pucker=)`). Q is missing for a ring of 3 or 4 atoms. Maps over an array of sets, a tuple of arrays; a set that is no ring is E0313 |
| `pseudorotation(r: set)` | `(float °, float °)` | of the ring each set is, Altona and Sundaralingam's phase P in \[0, 360) and amplitude τm of a furanose, from O4', C1', C2', C3', C4': C3'-endo near P = 18°, C2'-endo near 162°. Missing for any other ring |
| `planarity(p: points)` | `float` Å | prelude: the RMS distance of the points from their plane of least spread, `sqrt(mean((d @ v[:, 0])**2))` with d and v as `normal` has them; 0 for a flat ring. Drawn as `normal` is |
| `shape_weights(p: points, weights='mass')` | `float[3]` | prelude: how linear, planar and isotropic the points are, `(l2 - l1, 2 (l1 - l0), 3 l0) / (l0 + l1 + l2)` with l the eigenvalues of the gyration tensor, ascending; they sum to 1, as v1's. Unpack them as `lin, plan, iso = shape_weights(s)`. Drawn as three arrows from the centre along the principal axes, each as long as the spread along it |
| `within(r, of: points)` | `set`, frame | the scope's particles within r of any particle or point of `of`: d <= r, with d the bits `distance()` gives for the pair, under the minimum image; `of=` is always written, so `within(5.0, of=protein)` reads as it means and the radius cannot be mistaken for the set. `within(5.0, protein)` is E0203, with the fix `of=protein` |

### Contacts

`contacts(a, b=None, surface_distance=1.0, cutoff=None, bond_separation=4)` is, per frame, of each set of a and each set of b, whether two of their particles touch under the minimum image (md\_contact): a contact map. Without b, of a with itself, `bool[n][n]` and symmetric. The particles are those the sets hold: heavy atoms alone are `rs.atom(element=not 'H')`. `mean(contacts(rs), axis='frame')` is how often each pair is in contact, `sum(contacts(rs), axis=1)` each residue's contacts.

- **Touching, by surfaces.** By default two particles touch when their van der Waals surfaces are within surface\_distance, Å, `r < r_a + r_b + surface_distance`, so one setting suits every element and coarse-grained beads, which have radii of their own: two carbons touch within 4.4 Å, two oxygens within 4.0. Atoms of no known element, whose radius is a placeholder, are W0610; a virtual site, as the M of a 4 site water, has no radius and touches nothing.
- **Touching, by centres.** `cutoff=` counts centres within it instead, as MDTraj's 4.5 Å between heavy atoms or 8 Å between Cα do. Given both is E0313.
- **Neighbours along the bonds are left out.** Two sets joined by a path of at most bond\_separation bonds, from a particle of one to a particle of the other, are in no contact, and a set is 0 bonds from itself and from one it shares a particle with. Along a protein's strand a residue is 1 bond from its neighbours and 4 from theirs, so the default 4 leaves out the two neighbours on either side, as MDTraj's contacts do; single particles 4 bonds apart, as ChimeraX's bondSeparation. As the bonds go, the two ends of a cyclic peptide are neighbours, the two cysteines of a disulfide too, and two residues across a chain break are not; along a nucleic acid the next residue but one is 7 bonds away. Without bonds, as coarse-grained beads read without their topology, nothing is left out (W0611); `bond_separation=0` leaves nothing out.

A matrix of distances needs no special function; broadcasting gives it: `distance(c[:, None], c[None, :])`.

### Every form of distance

`distance` is a prelude function with two forms. `distance(a, b)` is `norm(displacement(a, b))` between points. `distance(a, b, between='closest')` calls `_between`, whose parameters are `points`: one call takes one group of points, a set's particles, positions `float[n][3]` or one point, and computes what `min(distance(a.xyz[:, None], b.xyz))` would, through `closest_pair`; `'farthest'` is `max`, through `farthest_pair`. An array of sets maps, adding its dimensions, so residues of different sizes never meet in one array, and no matrix of every pair is ever made. Everything else follows from the point rule, the kinds and broadcasting: each argument's kind decides what it becomes and which dimension it adds, and the dimensions broadcast as for any function. Every form gives Å under the minimum image and is frame stage because positions are.

The examples use these names:

```python
# on T
p      = particle(resname='GTP').com              # -> float[3] Å
ps     = particle(resname='GTP').xyz              # -> float[32][3] Å
mg     = particle(name='MG')                      # -> set: one particle
gtp    = particle(resname='GTP')                  # -> set: 32 particles
vlb    = particle(resname='VLB')                  # -> set: 59 particles
res_a  = residue(chain='A', kind='amino_acid')    # -> set[433]
cas    = [particle(r, name='CA') for r in res_a]  # -> set[433]: one particle each
near   = within(5.0, of=vlb)                       # -> set, frame: its size changes per frame
near_r = residue(within(5.0, of=vlb))            # -> set[?], frame
near_p = within(5.0, vlb)                           # error E0203: of= is always written; within(5.0, of=vlb)
near_n = within(0.5 nm, of=vlb)                     # -> set, frame: the same as near
b_gtp  = bfactor(gtp)                             # -> float[32] Å²
```

| Kind | On T | Without `between=` | With `between=` | Adds |
| --- | --- | --- | --- | --- |
| a position, `float[3]` | `p`, `[0.0, 0.0, 0.0]` | itself | a group of one point | — |
| positions, `float[n][3]` | `ps`, `res_a.com` | n points, adding `[n]` | one group of n points | — |
| a set of one particle | `mg`, `cas[0]`, `gtp[0]` | its position | its particle | — |
| a set of several particles | `gtp`, `vlb` | E0302; `gtp.com` is a point | its particles | — |
| an array of one-particle sets | `cas` | one position per set | one particle per set | `[k]` |
| an array of sets | `res_a` | E0302; `res_a.com` is `float[433][3]` | each set's particles | `[k]` |
| a set that changes per frame | `near` | E0302; `near.com` is a point | its particles in each frame; missing in a frame where it is empty | — |
| an array of sets that changes per frame | `near_r` | E0302; `near_r.com` is `float[?][3]` | each set's particles | `[?]` |
| an int | `12` | E0302 | E0302 | — |
| a set known to be empty | `particle(resname='ATP')` | missing, with W0601 | missing, with W0601 | — |

Under `between=` positions are one group, as a set's particles are: `ps` against `vlb` is one closest approach, `float`. Each point's own nearest is the reduction of the matrix, `min(distance(ps[:, None], vlb.xyz), axis=1)`, `float[32]`, which is computed by the same search and never made (see Reductions over every pair).

So a point against a point is `float`, a point against `cas` or `res_a.com` is `float[433]`, two arrays of the same extent pair element by element, and two different `?` or two different extents are E0301. A dimension of unknown length, `[?]`, broadcasts only with 1 or with the same `?`. A result with `[?]` is not published (W0401) until it is reduced. The forms beyond one dimension, and the edge cases:

```python
# on T, with the names above
cm    = distance(res_a[:, None], res_a, between='closest')    # -> float[433][433] Å: a residue contact map
cc    = distance(res_a.com[:, None], res_a.com)               # -> float[433][433] Å: centre to centre
far   = distance(gtp, vlb, between='farthest')                # -> float Å
one   = distance(res_a[0:1], res_a.com)                       # error E0302: a set[1] of several particles
st    = distance(res_a[0:1].com, res_a.com)                   # -> float[433] Å: the [1] stretches
lab   = distance(cas[0:2], cas[2:4])                          # -> float[2] Å, labelled MET1/A–GLU3/A, ARG2/A–CYS4/A: slices of one array, so no W0605
zero  = distance(cas, cas)                                    # -> float[433] Å, all zero
self_ = distance(gtp, gtp, between='closest')                 # warning W0608 -> float Å: zero, each particle paired with itself
n3    = sum(distance(near_r, mg, between='closest') < 3.0)     # -> int, frame: reduced, so it can be published
bad   = distance(near_r, cas, between='closest')              # error E0301: [?] and [433] do not broadcast
empty = distance(particle(resname='ATP'), mg)               # warning W0601, W0405 -> float Å | missing: empty on T, so missing in every frame

# v1's distance_pair: every particle of a against every particle of b, minimum image
pairs = distance(gtp.xyz[:, None], vlb.xyz)                   # -> float[32][59] Å: row i is GTP particle i
flat  = flatten(pairs)                                        # -> float[1888] Å: v1's layout, b varying fastest
four  = distance(particle(res_a[0:4]).xyz[:, None], vlb.xyz)                # -> float[34][59] Å: v1 merged an array of sets; VIAL says so with particle()
```

### Reductions over every pair

A matrix of every pair is how a reduction over pairs is written, never how it is computed. When a minimum, a maximum or a count within a cutoff reduces a matrix of distances built by broadcasting, the compiler computes it with the search of `closest_pair`, or a spatial search for counts and each row's nearest, and the matrix is never made. The rule is applied when the checked program is lowered to the array IR, so it holds whatever the optimizer does, and it sees through names, the prelude's `distance` and mapped defs: a private `dm` whose only use is `min(dm)` is never made either. The results are exactly those of the matrix, in 32-bit floats under the minimum image; missing entries are skipped, and NaN is not, as in any reduction.

| Written, with `dm = distance(a[:, None], b)` over points | Computed as |
| --- | --- |
| `min(dm)`, `max(dm)` | the closest or farthest pair, as `closest_pair(a, b)` |
| `min(dm, axis=1)`, `argmin(dm, axis=1)` | each point of a's nearest point of b, as `closest_pair(a[:, None], b)` maps |
| `sum(dm < r)`, `sum(dm < r, axis=1)` | the pairs within r, or each point of a's count within r: coordination numbers, contacts |
| `any(dm < r, axis=1)` | the points of a with a point of b within r |

The same holds along columns (`axis=0`), for `<=`, and for `max` and `argmax`. `max(dm)` is `farthest_pair`'s search; `max` and `argmax` along an axis have no cutoff to search within, so they compute every pair, a row at a time, and store none. A name starting with `_` is not evaluated for its own sake, since nothing but hover reads it, so `_dm = distance(...)` used only by reductions is never made.

A minimum that pairs every point with itself is zero, which is rarely what was meant: the nearest residue to each residue is itself. W0608 says so, and offers `distinct=True`, which leaves out the pairs of a particle or unit with itself.

```python
# on T
res_a = residue(chain='A', kind='amino_acid')               # -> set[433]
vlb   = particle(resname='VLB')                             # -> set
c     = res_a.com                                            # -> float[433][3] Å
dm    = distance(c[:, None], c)                               # -> float[433][433] Å, frame: hover evaluates it
nn    = min(dm, axis=1)                                       # warning W0608 -> float[433] Å: zeros, each centre its own nearest
dn, i, j = closest_pair(c[:, None], c, distinct=True)         # -> float[433] Å and int[433] and int[433]: each residue's nearest other residue
cnt   = sum(distance(c[:, None], vlb.xyz) < 8.0, axis=1)      # -> int[433], frame: VLB particles within 8 Å of each centre, counted by the search
```

### Structure

| Function | Result | Notes |
| --- | --- | --- |
| `fit(p, ref, on=None, weights=None)` | `float[n][3]` Å | superposes p onto ref using the particles in `on`, applied to all of p; equal weights, by mass with `weights='mass'`, or one per point |
| `rmsd(p, ref, on=None, weights=None, superpose=True)` | `float` Å | prelude: the weighted root mean square of `q - ref`, with `q = fit(p, ref)`, or `p` itself when `superpose=False`; weights are equal, by mass with `weights='mass'`, or one per point, in the fit and the mean alike |
| `rmsf(p, superpose=True)` | `float[n]` Å, trajectory | prelude: each particle's root mean square fluctuation about its mean position over the frames, `sqrt(sum(var(q, axis='frame'), axis=1))`, with q every frame fitted on the first, or the positions as they are when `superpose=False`. One value per particle of the set, so `mean(rmsf(protein), by=residue)` is each residue's |

Positions from the same set pair by particle. Positions from different sets pair in order: different counts do not broadcast (E0301), and different particles paired by position give W0605, which names the first pair that differs; slices of one set do not warn. To pair by residue id and particle name, pair the sets first with `common(sa, sb, match='label')`; it keeps only the particles present in both.

```python
# on T
gtp  = particle(resname='GTP')
gdp  = particle(resname='GDP')
vlb  = particle(resname='VLB')
d1   = distance(gtp.com, gdp.com)                      # -> float Å: centre to centre
d2   = distance(gtp, vlb, between='closest')           # -> float Å: the closest pair of particles
d3   = distance(gtp, gdp)                              # error E0302: GTP has 32 particles; write .com or between=
pg   = particle(resname='GTP', name='PG')            # -> set: one particle
d4   = distance(pg, particle(name='MG'))             # -> float Å: single particles are points
a    = angle(gtp.com, gdp.com, vlb.com)                # -> float °
pos  = gtp.xyz                                        # -> float[32][3] Å, frame
cg   = gtp.com                                         # -> float[3] Å
near = within(5.0, of=vlb)                            # -> set, frame
bad  = distance(12, gtp.com)                           # error E0302
```

```python
# on P
ca   = particle(name='CA')
tw   = dihedral(ca[0], ca[1], ca[2], ca[3])            # -> float °, frame
ref0 = at(ca.xyz, frame=0)                             # -> float[15][3] Å, static
r    = rmsd(ca, ref0)                                  # -> float Å, frame: a points parameter takes the set
raw  = rmsd(ca, ref0, superpose=False)                 # -> float Å, frame
_f   = fit(particle.xyz, at(particle.xyz, frame=0), on=ca)   # -> float[153][3] Å, frame
half = rmsd(ca[0:7], ca[8:15])                         # -> float Å, frame: slices of one set pair in order without W0605
odd  = rmsd(ca[0:7], ca[7:15])                         # error E0301: [7][3] and [8][3] do not broadcast
sw   = shape_weights(particle)                         # -> float[3], frame: linear, planar and isotropic, summing to 1
lin, plan, iso = shape_weights(particle)               # -> float and float and float
swr  = shape_weights(residue)                          # -> float[15][3], frame: points maps over the residues
```

What v1 had besides: contact maps are `contacts()`, hydrogen bonds `bond(kind='hydrogen')`, secondary structure `residue(ss=)`, and ring pucker `pucker()`, `pseudorotation()` and `ring(pucker=)`. The volumes, `sdf` and `density`, are under Volumes, and `rdf` under Frames.

## Built-in functions: reductions, math and arrays

Reductions remove dimensions, math works elementwise, and the array functions say how values pair or where they go.

### Reductions

| Function | Result | Unit |
| --- | --- | --- |
| `sum`, `mean`, `min`, `max` | the dimensions not reduced | the argument's |
| `std`, `var` | the dimensions not reduced | the argument's; squared for `var` |
| `median`, `percentile(a, q)` | the dimensions not reduced: the middle value, or the q-th percentile (0 to 100, known when compiling), interpolated between the two nearest as NumPy's default; a float | the argument's |
| `prod` | the dimensions not reduced | none: it takes unitless numbers (E0313), since the unit of a product depends on how many there are |
| `any`, `all` | `bool` | none |
| `argmin`, `argmax` | `int`: a position along the reduced dimension | none |
| `len(a)` | `int`: the extent of the first dimension | none |

`count(s)` is for sets only: the number of particles in each set, mapping over an array of sets like `com`. How many values of a bool array are true is `sum(mask)`, an `int`.

- `axis=` takes an int, negative from the end, a tuple, or `'frame'`. Without it every dimension is reduced, as in NumPy, but never the frame. Every reduction takes `axis='frame'`, `median` and `percentile` included: they gather the series, where `sum`, `mean`, `std` and `var` stream.
- `by=` reduces in groups; see the indexing section. A reduction over an extent that is empty in some frame gives its identity where it has one, 0 for sum and len, 1 for prod, false for any and true for all, and otherwise a missing value, for min, max, mean, median, percentile, std, var, argmin and argmax, with W0405.
- `len(a)` is the extent of the first dimension, so `len(residue)` is the number of residues. One set has no dimension: its particles are `count(s)`, and `len(s)` is E0313 with that fix. So `len` is always how many sets and `count` how many particles in each, whatever is given.
- `min(a, b)` and `max(a, b)` with two arguments work elementwise, as Python's do; with one argument they reduce.
- Sums accumulate in 64 bits in one fixed order, the same in every backend. An integer sum that does not fit in 32 bits is R0102 rather than wrapping around.
- `mean`, `std` and `var` of a periodic value, such as a dihedral, are circular, as `smooth` is, and hover says so. The mean is the direction of the summed unit vectors, `atan2(Σ sin, Σ cos)`, in the value's own range, so the mean of 179° and −179° is 180°, not 0°. It keeps the period. `std` is the circular standard deviation, `sqrt(−2 ln R)` in the value's unit, where R is the length of the mean unit vector; `var` is its square, so `var == std**2` holds for every value. Neither is periodic. When R is 0, as for 0° and 180°, there is no mean direction and the spread is unbounded: all three are missing. All three stream over frames, since they need only the sums of sines and cosines. `sum`, `min` and `max` stay arithmetic on the values as given, and the arithmetic mean is `sum(x) / len(x)`.

### Math

| Function | Takes | Gives |
| --- | --- | --- |
| `abs`, `floor`, `ceil`, `round`, `clip(x, lo, hi)` | any unit | the same unit |
| `sqrt` | any unit | the unit's square root |
| `exp`, `log`, `log10` | no unit | no unit |
| `sin`, `cos`, `tan` | an angle | no unit |
| `asin`, `acos`, `atan`, `atan2(y, x)` | no unit | degrees |
| `dot(u, v)` | arrays whose last dimensions match | **not NumPy's `dot`**: the sum of products over the last dimension, row by row, so `dot(a, b)` on two `float[n][3]` is `float[n]`, one dot product per row. NumPy calls this `vecdot`; its `dot` of two matrices is `a @ b` here |
| `a @ b` | matrices and vectors | the matrix product, as NumPy's `matmul`; a float of ints too, as `dot` and `cross` are |
| `cross(u, v)` | last dimension 3 | the cross product, row by row |
| `norm(v, axis=-1)`, `normalize(v)` | any float array | the length over a dimension; v divided by it |
| `where(c, a, b)` | a bool array and two values | elementwise choice |
| `unitless(x)` | any unit | no unit, without a warning |
| `float(x)`, `int(x)` | any | the same values as float or int, keeping the unit; int truncates toward zero |
| `pi` | — | 3.1415927, a float: `2 * pi * r`. Angles are degrees, so `sin(90)` needs no pi |

### Arrays

| Function | Does |
| --- | --- |
| `diff(a, axis=0)` | differences of neighbours along a dimension, as NumPy's |
| `cumsum(a, axis=0)` | the running sum along a dimension, the same shape; a missing value and what follows it stay missing. Over frames it is `cumulative(x)` (E0316 points there) |
| `sort(a, axis=-1)`, `argsort(a, axis=-1)` | the values along a dimension in ascending order, or the positions that would put them there, stable; missing values and NaN go last. Sorted, the dimension no longer describes what it ran over, so `sort(d)[r]` is a position, not a residue |
| `zip(a, b)` | Python's: pairs elements in order, for comprehensions |
| `range(n)` | Python's: positions 0 to n−1 |
| `common(a, b, match='id')` | the elements of a and b that match, as two arrays in a's order. `match='id'` matches the residue id, and for particles also the particle name; `match='label'` adds the residue name. Neither looks at the chain, so chain A pairs with chain B |
| `label(a, axis=0)` | the labels of a dimension |
| `spread(values, groups, combine=None)` | gives each particle of a group that group's value, the reverse of `by=`; the result runs over `particle(groups)`. `combine='mean'`, `'max'` or `'first'` is required where groups overlap (E0306) |
| `missing_where(c, x)` | x with the entries where c is true marked missing; the type becomes optional |
| `valid(x)` | a bool array: true where x is present |
| `filled(x, v)` | x with its missing entries replaced by v; the type is no longer optional |

```python
# on P
ca    = particle(name='CA')
c1    = distance(ca.com, ca[0])                # -> float Å: from the centre of the CAs to the first CA
dd    = distance(ca.xyz, ca[0])                # -> float[15] Å, frame: one distance per CA
total = sum(dd)                                # -> float Å, frame
far   = argmax(dd)                             # -> int, frame
n5    = sum(dd > 5.0)                          # -> int, frame
lo    = min(dd, 5.0)                           # -> float[15] Å, frame
mn    = min(dd)                                # -> float Å, frame
w     = where(dd > 5.0, dd, 0.0)               # -> float[15] Å, frame
bv    = diff(ca.xyz, axis=0)                   # -> float[14][3] Å, frame: CA to CA vectors
bl    = norm(bv)                               # -> float[14] Å, frame
cosb  = dot(normalize(bv[:-1]), normalize(bv[1:]))   # -> float[13], frame
t_m   = mean(dd, axis='frame')                 # -> float[15] Å, trajectory
all_m = mean(dd, axis=(0, 'frame'))            # -> float Å, trajectory
cs    = cos(angle(ca[0], ca[1], ca[2]))        # -> float, frame
pairs = [distance(x.com, y.com) for x, y in zip(residue[0:7], residue[8:15])]   # -> float[7] Å, frame
```

```python
# on T
res_a = residue(chain='A', kind='amino_acid')
vlb   = particle(resname='VLB')
d_res = distance(res_a, vlb, between='closest')     # -> float[433] Å: each residue's closest approach to VLB
shade = spread(d_res, res_a)                        # -> float[n] Å: over the particles of res_a; the groups do not overlap
rb    = residue(chain='B', kind='amino_acid')     # -> set[432]
a, b  = common(res_a, rb, match='id')               # -> set[424] and set[424]: the ids both chains have
dab   = distance(a.com, b.com)                      # -> float[424] Å, no warning: common paired them; labelled MET1/A–MET1/B, ARG2/A–ARG2/B, …, CYS4/A–ILE4/B, …
```

## Arrays: building, reshaping, joining and linear algebra

Arrays can be built, reshaped, joined and used in linear algebra. Everything follows NumPy unless a row says otherwise.

### Building

| Function | Result |
| --- | --- |
| `zeros(shape)`, `ones(shape)`, `full(shape, value)` | a float array of that shape, with no unit until it meets one, as a bare number; unit= gives one. zeros\_like(x) and ones\_like(x) keep x's dtype, shape, unit and descriptions |
| `shape(a)` | a's extents; they also remember what each dimension runs over |
| `linspace(lo, hi, n)`, `arange(lo, hi, step)` | a one-dimensional float array |
| `eye(n)` | the n by n identity matrix |

A shape is an int, a tuple of ints such as `(10, 3)`, or `shape(a)`. `zeros(shape(res_a))` is `float[433]` and carries the residue labels; `zeros((10, 3))` carries no descriptions.

### Reshaping

| Function | Result |
| --- | --- |
| `reshape(a, shape)` | the same values in a new shape with as many elements; `-1` infers one extent (E0307) |
| `flatten(a)` | one dimension; labels combine, such as `CA/ALA12/A:x` |

Values are never changed in place, so NumPy's distinction between views and copies never shows.

### Joining

| Function | Result |
| --- | --- |
| `concatenate(list, axis=0)` | the arrays of a tuple, or of a list literal written in the call, joined along an existing dimension rather than stacked; the other extents must match (E0309). Arrays of sets join along their first dimension, `set[k][w]` included |
| `[a, b, c]` | the list literal stacks: a new first dimension, one entry per item of the same shape. Items that are top-level names give their names as labels, so `[d_gtp, d_gdp]` is labelled `d_gtp`, `d_gdp`. There is no `stack()` |

### Linear algebra

| Function | Result |
| --- | --- |
| `a @ b` | the matrix product, as NumPy's `matmul` |
| `dot(u, v)` | the sum of products over the last dimension, row by row |
| `covariance(x, axis='frame')` | `float[n][n]` for x of shape `[n]`; over frames it streams, in one pass |
| `eigh(m)` | eigenvalues in ascending order and eigenvectors in the columns, as NumPy's |
| `trace(m)`, `det(m)`, `inv(m)`, `solve(m, b)` | over square matrices (E0310) |

An outer product is broadcasting: `u[:, None] * v[None, :]`.

### Example: principal components

```python
# on P
ca    = particle(name='CA')
ref0  = at(ca.xyz, frame=0)
_p    = fit(ca.xyz, ref0)                                # -> float[15][3] Å, frame
_q    = flatten(_p)                                      # -> float[45] Å, frame
C     = covariance(_q, axis='frame')                     # -> float[45][45] Å², trajectory
w, v  = eigh(C)                                          # -> float[45] Å² and float[45][45], trajectory
frac  = w[::-1] / sum(w)                                 # -> float[45], trajectory: the share of variance, largest first
pcs   = (_q - mean(_q, axis='frame')) @ v[:, [-1, -2]]   # -> float[2] Å, trajectory, per frame, pass 2: PC1 and PC2
mode1 = reshape(v[:, -1], shape(_p))                     # -> float[15][3]: the largest mode as motion per particle
```

A covariance over n values takes n² numbers: 3,000 coordinates, the CAs of a 1,000-residue protein, take 36 MB.

```python
# on T
res_a = residue(chain='A', kind='amino_acid')
w0    = zeros(shape(res_a))                              # -> float[433]: with the residue labels
grid  = zeros((10, 3))                                   # -> float[10][3]
r     = linspace(0.0, 20.0, 81)                          # -> float[81]
I     = eye(3)                                           # -> float[3][3]
gtp   = particle(resname='GTP')
gdp   = particle(resname='GDP')
vlb   = particle(resname='VLB')
d_gtp = distance(gtp.com, vlb.com)
d_gdp = distance(gdp.com, vlb.com)
dd    = [d_gtp, d_gdp]                                   # -> float[2] Å, labelled d_gtp, d_gdp
ab    = concatenate([residue(id=1..4, chain='A'), residue(id=1..4, chain='B')])     # -> set[8]
bad   = reshape(res_a.com, (400, 3))                     # error E0307: 1,299 values do not fill 1,200
```

## Built-in functions: sets, patterns, bonds, attributes and frames

### Sets

| Form | Gives |
| --- | --- |
| `a and b`, `a or b`, `not a` | intersection, union, and complement within the scope; an array of sets with one set is taken set by set |
| `any(arr, axis=)`, `all(arr, axis=)` | the union, or the intersection, of an array of sets along a dimension; the reductions of `or` and `and`. There is no `union()` |
| `particle(x)` | the particles of a set or an array of sets, as one set: the plain union, `any(rs)` for an array, which never reaches outside what it is given. `residue(x)` and the other grouping selectors do reach out, to the whole units that touch x |
| `count(s)` | `int`: the number of particles |

```python
# on T
lig  = particle(resname=['GTP', 'GDP', 'VLB'])       # -> set
sa   = particle(chain='A') and protein               # -> set
side = protein and not backbone                        # -> set
both = any(residue(id=501))                             # -> set: GTP and GDP merged
none = count(particle(chain='C') and protein)        # -> 0
ala_n  = residue('ALA') and particle(name='N')      # -> set[60]: an array with a set, set by set
ala_ca = residue('ALA') and particle(name='CA')
ala_c  = residue('ALA') and particle(name='C')
bend   = angle(ala_n, ala_ca, ala_c)                   # -> float[60] °: each set is known to hold one particle
```

### Patterns

| Function | Result |
| --- | --- |
| `smiles(pattern, scope=None, level='molecule', mode='unique')` | `set[k]`: one set per match |
| `smiles_atoms(pattern, ...)` | `set[k][w]`: one particle per pattern atom, in pattern order; only the atoms tagged with a class such as `[C:1]` when the pattern has classes, in class order |
| `mcs(*structures, match='element', least=0.5)` | `set[k][w]`: which particles of each structure play the parts of which of the first, structures that are not the same (a mutant, GTP and GDP, the rings of PHE and TYR). Every positional argument is a set or an array of sets; every structure, in order, is matched onto the first, and the columns are the first's particles that all of them have a part for, ascending. `mcs(gtp, gdp)` is `set[2][28]`, `mcs(phe, tyr)` with four of each `set[8][w]`, `mcs(residue[0:5])` the five residues on what they share. Alike structures share one mapping, found once. What `sdf` takes as structures |

`mcs` finds the largest set of heavy atoms a structure and the first have in common, connected, alike by element (or by element and name, `match='name'`), with the same bonds both ways round, whatever their orders; hydrogens are left out. Two polymers, two residues or more of amino acids or nucleotides each, are matched residue by residue: the residues aligned by name in order, a pair of one name by atom name and a pair of two names as a graph. Anything else is matched as one graph, exactly, which takes microseconds for residues and less than a millisecond for a ligand of 60 heavy atoms; more than 1024 heavy atoms is too many (E0321), and a search that gives up keeps the largest it found (W0408). The bonds alone do not tell symmetric atoms apart, the oxygens of a phosphate or the sides of a ring: of the mappings they allow, evaluation keeps the one that fits best at frame 0. Fewer than `least` of the smaller structure's heavy atoms in common with the first is E0321: any two molecules have a few carbons in common. Rows of one array pair without W0605, as slices of one array do, so `rmsd(m[1].xyz, m[0].xyz)` is the deviation of the second from the first.

`level` is where a match may lie: within a `'molecule'`, a `'residue'` or a `'part'`. `mode` is `'unique'`, one match per distinct set of atoms, or of tagged atoms when the pattern has classes; `'all'`, every mapping; `'one_per_unit'`; or `'disjoint'`, which keeps the first of overlapping matches. Matches may overlap, and the compiler knows where. A hydrogen in a pattern is mapped onto one hydrogen of its atom, never searched.

Hydrogens and charges follow md\_match, with one exception. An organic-subset atom such as `C` leaves its hydrogen count and charge open, and a bracket atom such as `[CH2]` fixes them. A bracket atom that only adds a class, such as `[C:1]`, leaves them open too, so tagging an atom never changes what it matches; `[CH1:1]` fixes the count, and `[Fe:1]` means what `[Fe]` does. Where the file has no bond orders, md\_chem perceives them and the pattern's orders are tested on those, as md\_match does, so a carboxylate's two oxygens both match =O.

```python
# on T
po4  = smiles("O=P(O)(O)O")                            # -> set[5]: three phosphates of GTP, two of GDP
```

```python
# on P
phi  = dihedral(smiles_atoms("[C:1](=O)[N:2][C:3][C:4]=O"))   # -> float[14] °, frame: φ of residues 2 to 15; residue 15's O and OXT give one match, since matches are unique over the tagged atoms
```

### Bonds

| Function | Result |
| --- | --- |
| `bond`, `bond[i]` | written bare, every bond the system stores, of every kind, in its order, `set[n][2]`: `bond[i]` is its bond i, `set[2]` (see below) |
| `bond(s=None, kind=, order=, origin=)` | `set[n][2]`: per bond, its two particles as one-particle sets, for the bonds with both ends in s, of the kinds, orders and origins given. Without `kind=`, the strong bonds, `kind='covalent'`: covalent and coordinate. There is no `bond` dtype |
| `formed(s=None, tolerance=0.1, breakable=['file', 'inferred'])`, `broken(...)` | `set[?][2]`, frame: the bonds of each frame against the system's, with an atom in s: those formed that the system does not have, or the system's broken. A bond breaks beyond (1 + tolerance) times its cutoff and forms within (1 − tolerance) times it, so it does not flicker as it vibrates near one; only the bonds of the breakable origins break, so a force field topology's hold, as they do in a classical run. A coarse grained system has none. `formed()` and `broken()` of one scope and settings share one computation per frame. As viamd's Track bond changes finds them, and draws them |

Its keywords take and/or/not, as a selector's do:

| Keyword | Matches | Values |
| --- | --- | --- |
| `kind` | what holds the two particles, one kind per bond: `coordinate`, a metal and its ligand, a covalent bond whose pair of electrons comes from one atom; `metallic`, two atoms of a metallic phase; `elastic`, a spring of a force field's elastic network, which connects nothing; `hydrogen`, a hydrogen bond, D–H…A, those the data gives or a user marks and those found at each frame from the geometry, see below; `ionic`, between two ions or charged groups, a salt bridge; `halogen`, a halogen bond, C–X…A; `contact`, a non-covalent bond of no particular kind, as a user marks one. Two words take in several: `covalent` the bond graph, covalent and coordinate bonds, so a covalent bond alone is `'covalent' and not 'coordinate'`; `interaction` the non-covalent bonds, `contact`, `hydrogen`, `ionic` and `halogen`, so `'interaction' and not 'contact'` is the other three. A bond is of one kind, so and between two kinds holds for none (W0601) | a string or list |
| `order` | 1, 2, 3 or 4 (a quadruple bond, of two metals), or for a bond of resonance its word, `aromatic` in an aromatic ring, `delocalized` outside of rings, as a carboxylate's two C–O: as SDF (4) and MOL2 (`ar`) write an aromatic bond, and RDKit's types have it. The order mdlib holds beneath a resonance is one Kekulé structure, and is no order of the bond. A bond of unknown order, as a coordinate one, has none: `order=not 1` is the bonds of another order | an int, `a..b`, a word, or a list |
| `origin` | where it comes from: `file` (a PDB file's CONECT, LINK and SSBOND records, an mmCIF file's struct_conn, with its kinds: covalent, metal coordination, hydrogen bonds of base pairs, salt bridges), `topology` (a force field's), `user` (added by hand), `inferred` (from the distances) | a string or list |

**Which bonds.** The strong bonds, `covalent`, covalent and coordinate, the bonds shown, are the bond graph that mdlib builds the molecules, rings and chemistry from, and what `bond()` gives without `kind=`; the others are kept apart and come with `kind=`. A set that changes per frame, as `bond(within(5.0, of=x))`, gives the bonds of the system among its particles at each frame, its keywords' and/or/not as a selector's.

**Found per frame.** Three kinds come and go from frame to frame, so besides those the system holds, `bond()` finds them at each frame from the geometry where its keywords let one through. They are then per frame, of origin `inferred`, and have no order, so `origin='user'` gives the marked ones alone and an `order=` none of them; where the system holds the same pair, it is its own. W0601 says where none of the kinds asked for can be found.

| Kind | Found as | Criteria |
| --- | --- | --- |
| `hydrogen` | H…A, the hydrogen first; one bond per hydrogen | md\_hbond: the roles perceived from the chemistry, H…A at most 2.5 Å, D–H…A at least 120°, and the acceptor's angle. Only the hydrogens a system has donate: one without hydrogens on its N and O finds none |
| `ionic` | one bond per pair of groups of opposite charge, between their closest two atoms, the cation's first | md\_interaction: by the formal charges the chemistry perceives (at pH 7 for a residue without hydrogens: an Asp or Glu anionic, a Lys or Arg cationic, a His neutral) and the ions'. A group is the atoms its charge is spread over, those of delocalized bonds (a carboxylate's two O, a guanidinium's three N, a phosphate's O), or a charged atom alone. Two groups bond when two of their charged atoms, their N, O and S, are within 4.0 Å, as Barlow and Thornton take a salt bridge |
| `halogen` | C–X…A, X first | md\_interaction: a Cl, Br or I bonded to a C towards an acceptor as the hydrogen bonds' (an O or N with a free lone pair, a divalent S), X…A within the sum of their van der Waals radii, 3.27 Å for Cl…O, and C–X…A at least 140° |

Atoms within three bonds of each other are in neither an ionic nor a halogen bond. `kind='interaction' and not 'contact'` is the three kinds together. A file's hydrogen bonds, as an mmCIF file's of the base pairs, are between the donor and the acceptor, so the same hydrogen bond can be both the file's, N…O, and one found at a frame, H…O.

**Within a set.** The bonds with both ends in a set are `bond(s, ...)`, never `bond(...) and s`: `and`, `or` and `not` on bonds would take each end of a bond apart, so a bond to a water under `and not water` would keep its other end, E0319, which offers the call. The set also narrows what is found at each frame to what can bond within it, as for a protein in water `bond(not water, kind='hydrogen')` looks at the protein's donors and acceptors and the waters near enough to compete for them, not at every water.

**What a frame changes.** `bond()` is always the system's bonds otherwise; what a frame changes of them, in a reaction, is asked for with `formed()` and `broken()`, which look at the bonds with an atom in s rather than both, as a reaction at the edge of s is still one: `len(formed(particle(resname='LIG')))` is the number of bonds the ligand forms at each frame.

Written bare, `bond` is every bond the system stores, of every kind, in its order, so `bond[i]` is the system's bond i, its two particles as `set[2]`, and `len(bond)` how many it stores. They are numbered by how stable they are: the bonds the files and the topology give, in their order, then the inferred, then the user's, and the interactions after them all, so a bond's number changes only when bonds as stable as it or more do: a given bond's when the files do, an inferred bond's when the bonds are inferred again, a user's when bonds are edited. A bond found at a frame is stored nowhere and has no number: it is named by its particles, `particle[[12, 13]]`, as viamd's hover writes it, which is also how to name a stored bond that must stay the same one whatever is inferred. `bond(...)` is a selection, numbered among itself as `particle(name='CA')[4]` is: without `kind=` it is the covalent bonds, so `bond()[4]` is the fifth of those, and need not be `bond[4]`.

```python
# on T
cov  = bond(particle(resname='VLB'))                 # -> set[n][2]: per bond, its two particles
b7   = bond[7]                                         # -> set[2]: the system's bond 7, its two particles
all_b = len(bond)                                      # -> int: every bond stored, of every kind
nb   = len(cov)                                        # -> int: the number of bonds
bl   = distance(cov[:, 0], cov[:, 1])                  # -> float[n] Å, frame: every bond length
long = cov[bl > 1.6]                                   # -> set[?][2], frame
strong = len(bond())                                   # -> 7085: covalent and coordinate
also   = len(bond(kind='covalent'))                    # -> 7085: the same
plain  = len(bond(kind='covalent' and not 'coordinate'))   # -> 7078: the covalent bonds alone
mg     = len(bond(kind='coordinate'))                  # -> 7: MG and its ligands
contact = len(bond(kind='contact'))                    # warning W0601 -> 0: none given or marked
salt   = bond(kind='ionic')                            # -> set[?][2], frame: the salt bridges, found from the geometry
n_salt = len(bond(kind='ionic'))                       # -> int, frame
gtp_s  = bond(within(6.0, of=particle(resname='GTP')), kind='ionic')   # -> set[?][2], frame: near GTP, both ends within
xb     = bond(kind='halogen')                          # warning W0601 -> set[?][2], frame: T has no Cl, Br or I
both   = bond(kind='hydrogen' and 'ionic')             # warning W0601 -> set[0][2]: a bond is of one kind
aro    = len(bond(order='aromatic'))                   # -> 681
asp    = len(bond(particle(resname='ASP'), order='delocalized'))   # -> 102: the two C–O of 51 carboxylates
multi  = len(bond(order=not 1))                        # -> 2000: 946 double, 681 aromatic and 373 delocalized
given  = len(bond(origin='file'))                      # -> 151: the file's CONECT records
hb     = bond(kind='hydrogen')                         # warning W0601 -> set[?][2], frame: T has no hydrogens on its N and O
near   = bond(within(5.0, of=particle(resname='GTP')), order=['aromatic', 'delocalized'])   # -> set[?][2], frame
bad_o  = bond(order='double')                          # error E0206: the orders are 1, 2, 3, 4, 'aromatic' or 'delocalized'
no_w   = bond(not water, kind='ionic')                 # -> set[?][2], frame: the salt bridges with no end in a water
bad_w  = bond(kind='ionic') and not water              # error E0319: and on bonds takes each end apart; bond(not water, kind='ionic')
```

### Attributes

`attr(path)` reads an attribute of the run, such as an energy term, with its unit: `<run>/<path>` in the system's attributes, where viamd names the run. A path with a glob matches several and gives one member each, labelled by name; they must agree in type, unit and shape. A path the run does not have is E0206. A per-frame attribute is read at each frame where the frame's time lands on its own time axis, as md_attribute_axis_map finds it: an energy file written at its own rate has its own axis. A frame it has no sample at is missing, and the type is optional where some frame of the run has none.

```python
# on a run with an energy file
pot  = attr("edr/Potential")                           # -> float kJ/mol, frame
coul = attr("edr/coul_sr_*")                           # -> float[k] kJ/mol, frame: labelled by the part * matched
lj   = attr("edr/lj_sr_*")                             # -> float[k] kJ/mol, frame
tot  = sum(coul)                                       # -> float kJ/mol, frame: summed within each frame
inter = sum(coul) + sum(lj)                            # -> float kJ/mol, frame: coul + lj would pair members by position
```

`attr(name, of=s)` reads a per-atom attribute at each particle of s: one value per particle, with the attribute's unit, by its name below `atom/`, as a particle's tooltip names it. The run's per-frame values, `<run>/atom/<name>`, come first where it has them, read at each frame as `attr(path)` reads a series; else the system's, `atom/<name>`, static. The set says what the values are of, so the name carries no `atom/` (E0206, with the name as the fix). Components and variants are dimensions after the particles', in that order: a dipole of three components is `float[n][3]`, a charge per electronic state `float[n][k]`. An atom the system's attribute gives no value, NaN, is missing; in the run's values a NaN is a value, as from arithmetic. An array of sets is E0318, as for `mass`: `attr(name, of=particle(rs))` reads their particles. `bfactor(s)` reads the same column as `attr('b_factor', of=s)`.

```python
# on T
occ   = attr('occupancy', of=particle(resname='GTP'))     # -> float[32]
b     = attr('b_factor', of=particle(resname='GTP'))      # -> float[32] Å²: the column bfactor() reads
occ_p = attr('atom/occupancy', of=protein)                # error E0206: the name below atom/, 'occupancy'
pol   = attr('polarizability', of=protein)                # error E0206: T's particles have b_factor, formal_charge and occupancy
occ_r = attr('occupancy', of=residue)                     # error E0318: of=particle(residue) reads their particles
```

### Frames

| Function | Result | Stage |
| --- | --- | --- |
| `mean`, `var`, `std`, `min`, `max`, `sum` with `axis='frame'` | the frame removed | trajectory; streams while frames load |
| `histogram(x, axis='frame', bins=, range=)` | `float[bins]`, with bin edges, over `range=lo..hi` or `(lo, hi)`: counts, or a density with density=True; values outside range are counted apart, below and above | trajectory; streams |
| `rdf(a, b, cutoff, bins=None)` | `float[bins]`, with bin edges: the radial distribution function of b about a, from 0 to cutoff= or over `lo..hi`, Å; bins 0.02 Å wide by default | trajectory; added up as frames load, its counts kept per frame |
| `smooth(x, n)` | keeps the frame | trajectory, per frame; the mean over a centred window of n frames, n odd, that shrinks at the ends; a float for ints. Circular for a periodic value, as `mean` |
| `derivative(x)` | keeps the frame; unit per ps | trajectory, per frame; central differences over time(), one-sided at the ends. A periodic value goes the short way round from each frame to the next, so a dihedral that passes 180° does not jump |
| `autocorrelation(x, max_lag=)` | `float[max_lag+1]` | trajectory; the mean removed and normalized to 1 at lag 0, so it has no unit; complete when its pass ends |
| `fold(step, x, init=)` | the state after each frame, with the type and shape of `init`; `step(state, x)` is a `def` | trajectory, per frame; frames in order, streams as they arrive in order; skip=False also steps over missing frames |
| `fold(step, x, init=, axis=0)` | along the first dimension of x within a frame: the state after each element, stacked, `[n]` and the shape of `init`; the last state is `[-1]` | that of x: a scan in order, of any length, which a `for` over a dynamic extent cannot be |
| `previous(x, n=1)`, `cumulative(x, op='sum')`, `ema(x, alpha)` | x from n frames back, missing in the first n and where that frame was missing; a running sum, min or max; an exponential moving average | trajectory, per frame; prelude, as folds |
| `at(x, frame=k)`, `at(x, time=t)` | frame k, or the frame closest to t | static |
| `time()`, `frame()` | `float64` ps, the one 64-bit value, rounded to 32 bits where it meets other data; `int` | frame |

```python
# on P
ca   = particle(name='CA')
ends = distance(ca[0], ca[14])                         # -> float Å, frame
h    = histogram(ends, axis='frame', bins=32, range=(0.0, 50.0))   # -> float[32], trajectory
sm   = smooth(ends, 5)                                 # -> float Å, trajectory, per frame
ac   = autocorrelation(ends, max_lag=10)               # -> float[11], trajectory
f    = frame()                                         # -> int, frame
rate = ends - previous(ends)                           # warning W0405 -> float Å | missing, trajectory, per frame: missing in frame 0

def step(state, x):
    return where(x > 30.0, state + 1, 0)
run  = fold(step, ends, init=0)                        # -> int, trajectory, per frame: frames in a row above 30 Å
long = max(run, axis='frame')                          # -> int, trajectory

def in_a_row(n, h):
    return where(h, n + 1, 0)
phi_   = backbone_angles(residue)[:, 0]               # -> float[15] °, frame: missing for the first residue
hel    = filled((phi_ > -100.0) and (phi_ < -30.0), False)   # -> bool[15], frame: a helical phi
row    = fold(in_a_row, hel, init=0, axis=0)           # -> int[15], frame: along the residues, how many in a row so far
longest = max(row)                                     # -> int, frame: the longest helical stretch of each frame

def add(s, v):
    return s + v
steps  = fold(add, [1.0, 2.0, 3.0, 4.0], init=0.0, axis=0)   # -> float[4]: 1, 3, 6, 10, as cumsum gives
```

### Radial distribution

`rdf(a, b, cutoff, bins=None)` is the radial distribution function g(r) of the points of b about the points of a, as `gmx rdf` gives it by default. a and b are each one set or points, `float[n][3]` Å: `residue.com` takes the residues' centres, and an array of sets is E0313, since several particles never quietly become one point. The cutoff is a length, the bins reaching from 0 to it, or `lo..hi` or `(lo, hi)` for a shell; it is known when compiling, as `bins=` is, which is by default as many bins as reach it 0.02 Å wide, GROMACS's `-bin`.

Each frame counts the pairs of a point of a and a point of b whose distance under the minimum image lies in a bin, by a spatial search, so no matrix of every pair is made; a particle is never paired with itself. Bin k is the pairs counted over what the same number of pairs spread evenly over each frame's cell would put in its shell, `n_k / (P · 4/3 π (r_k+1³ - r_k³))` with P the sum over the frames of `(N_a N_b - N_self) / V`: 1 at every distance for points that do not see each other, and without a unit. A frame without a unit cell, or whose cell is less than twice the cutoff across at its narrowest, is left out with R0101, since the minimum image would miscount it; with no frame left, every bin is missing. The counts are kept per frame, so an rdf over a plot period is summed from them rather than read again. It is published as a curve, its bins' range beside it as `/range`, Å, and like a volume it is added up at the top level of a script (E0406).

```python
# on P
c    = particle(element='C')
h    = particle(element='H')
g    = rdf(c, h, 10.0)                                 # -> float[500], trajectory: bins 0.02 Å wide, as gmx rdf's
gn   = rdf(c, h, 1 nm, bins=250)                       # -> float[250], trajectory: 1 nm is 10 Å
hh   = rdf(h, h, 2.0..8.0)                             # -> float[300], trajectory: a shell; no particle is paired with itself
gr   = rdf(residue.com, particle(element='O'), 12.0)   # -> float[600], trajectory: about each residue's centre
bad  = rdf(residue, h, 10.0)                           # error E0313: residues of several particles; residue.com is their centres
```

### Volumes

`sdf` and `density` add up points over the frames: `sdf` in the frame of a structure, `density` in the run's frame. What they give is a `point_cloud`: each frame's points, quantized in the box the volume covers, kept in frame order (`md_point_cloud.h`). A volume is made of it on demand: each point spread over the eight voxels around it, by distance (cloud in cell), the sum divided by what was added: the frames, times the structures for an sdf. `volume(cloud)` makes it, on a grid and with a smoothing of its own; and wherever a float array is read, `max(s)` or `s * 2.0`, a cloud is the volume it makes by default. That is one way only: a volume is never a cloud again.

| Function | Result | Stage |
| --- | --- | --- |
| `sdf(structures, target, extent, samples=4, ref=None, weights=None, sigma=None)` | `point_cloud[nx][ny][nz]` count/Å³: target's points about the structures, each fitted every frame onto the reference by mass, with periodic boundaries, in a box reaching `extent` from the reference's centre along its principal axes | trajectory |
| `density(points, samples=4, box=None, weights=None, sigma=None)` | `point_cloud[nx][ny][nz]` count/Å³: the points in `box=((x0, y0, z0), (x1, y1, z1))`, each in the image nearest the box's centre; without box=, over the unit cell | trajectory |
| `volume(cloud, samples=None, sigma=None)` | `float[nx][ny][nz]` count/Å³: the cloud's volume on a grid of `samples` per Å over its box, smoothed by `sigma`; by default the cloud's own `samples` and smoothing | trajectory |

- **The type** of a cloud is that of the volume it makes by default, `point_cloud[nx][ny][nz]` with its unit: a name bound to a cloud is one, and what is computed of it is a `float` volume.
- **The grid** follows from what it covers: `samples` per Å along each axis, each axis rounded up to a multiple of 8, so a pocket and a whole box are sampled alike. A grid of more than 512³ voxels is sampled coarser to fit, with W0407 saying how. Extents, samples, box and sigma are known when compiling, so the type has the grid's extents. Over the unit cell, the grid is frame 0's cell, known when evaluating: its extents print as letters. A cell that changes keeps its voxels, in fractional coordinates.
- **The value** is absolute: particles per Å³, or with `weights=` (`'mass'`, or one number per point, such as `charge(...)`) the weights' unit per Å³. `[i][j][k]` runs along x, y and z of the volume's frame, k fastest.
- **Published**, a cloud is its points, under `script/<name>/points/`, and no volume: a volume over chosen frames, on another grid, smoothed or weighed otherwise, is made of them without reading the frames again (`md_point_cloud_from_attributes`, `md_point_cloud_volume`). A `volume(...)` is published as a grid, with `/origin` and `/basis`, Å, the corner of voxel `[0][0][0]` and one step along each index, in the volume's frame; `/bulk`, the same particles' density over the unit cell, in the volume's unit, so ρ/ρ_bulk is one division; and `/samples`, what was added. A volume computed of a cloud otherwise, `s * 2.0`, is not published.
- **Groups**: the points of a target that is a set are in groups, by element, or by element and mass with `weights='mass'`, so each group may be weighed and smoothed apart when a volume is made; points weighed by numbers keep their own weights.
- **sdf**: `structures` is static, and pairs particle by particle: a set or an array of sets alike, as many particles, of the same elements, or names where an element is not known, in the order of their particles (E0320); or `set[k][w]`, k structures whose column j plays one part in each, as `smiles_atoms` and `mcs` give them, columns alike. They are fitted onto `ref=`, static positions of one structure in that order, by default the first structure at frame 0. Everything else about an sdf is a keyword with a default: the call is `sdf(structures, target, extent)` until it needs more. The cloud's frame is the reference's centre of mass and principal axes; a structure that spreads over too much of the cell to place in a frame is left out of it. A structure's own particles are never its target. Drawing an sdf draws each structure with the pose that places the cloud on it.
- **Structures of different kinds**, PHE and TYR, a ligand and its analogue, are joined by what they have in common: `sdf(mcs(phe, tyr), ...)` fits them all on the columns `mcs` gives. A structure's atoms beyond the common ones are not fitted, and count as target where the target set holds them.
- `target` and `points` are one set or points, `float[n][3]` Å: `molecule(water).com` maps where the waters' centres are rather than every atom of them. `sigma=` is the smoothing a volume of the cloud gets by default: a Gaussian of that width, Å, for every point; `sigma=0` smooths nothing. Without it, each group of the points has a width of its own, its atoms' van der Waals radius over 2.5003, so that 90% of each point's weight lands within the radius of the atom it is: the groups of a set are its elements, so oxygen's points are smoothed by 0.61 Å and hydrogen's by 0.44 Å. One group of points not of known particles is not smoothed. The cloud publishes each group's as `<name>/points/group_sigmas`.
- A cloud is added up at the top level of a script: one inside a comprehension or a def mapped over groups would be an array of them, which is not supported yet (E0406). Over a plot period its volume is made of the period's frames' points.

```python
# on P
ala  = residue[1:5]                                  # -> set[4]: alike, ten particles each
o    = particle(name='O')
s    = sdf(ala, o, 6.0)                                # -> point_cloud[48][48][48] count/Å³, trajectory
sm   = sdf(ala, o, (6.0, 4.0, 3.0), samples=2, weights=mass(o))   # -> point_cloud[24][16][16] u/Å³, trajectory
cv   = density(particle(name='CA'), samples=1)       # -> point_cloud[a][b][c] count/Å³, trajectory: over the cell
box  = density(o, box=((0.0, 0.0, 0.0), (40.0, 40.0, 40.0)), sigma=0.5)   # -> point_cloud[160][160][160] count/Å³, trajectory
odd  = sdf(residue[0:5], o, 6.0)                     # error E0320: the first residue is not like the others
m    = mcs(residue[1], residue[14])                  # -> set[2][5]: the last residue has its OXT besides
pair = sdf(m, o, 6.0)                                  # -> point_cloud[48][48][48] count/Å³, trajectory: two structures, column by column
kin  = sdf(mcs(ala, residue[14:15]), o, 6.0)         # -> point_cloud[48][48][48] count/Å³, trajectory: five structures on the heavy atoms they share
v    = volume(s, samples=2, sigma=0.5)                 # -> float[24][24][24] count/Å³, trajectory: on a coarser grid, smoothed
peak = max(s)                                          # -> float count/Å³, trajectory: of the volume s makes by default
```

```python
# on T
phe  = residue('PHE')[0:4]
tyr  = residue('TYR')[0:4]
m    = mcs(particle(resname='GTP'), particle(resname='GDP'))   # -> set[2][28]: all of GDP, row 1, on GTP's atoms, row 0
dev  = rmsd(m[1].xyz, m[0].xyz)                        # -> float Å, frame
pair = mcs(phe[0], tyr[0], match='element')            # -> set[2][11]
aro  = mcs(phe, tyr, residue('TRP')[0:2])              # -> set[10][10]: what all three kinds share, a row each
far  = mcs(particle(resname='GTP'), particle(resname='VLB'))   # error E0321: 13 heavy atoms in common of 32 and 59
```

## Outputs: what is published and how

Every top-level name bound to a number or a set is published under `script/<name>`. Two kinds are not: a name starting with `_`, which says so itself, and a value whose length changes per frame, which has no series to be (W0401). Neither is an error: both are computed for what reads them, and hover shows every name. A selection is published whatever its length, as a recipe.

| Value | Published as | Alongside |
| --- | --- | --- |
| Static number | a constant | unit |
| Static array | one constant per label | labels, unit |
| Frame scalar, or a trajectory scalar per frame such as `smooth()` gives | a series over frames | unit |
| Frame value with one dimension | one series per label | labels, unit; per frame, the mean, variance and extent over the labels |
| Frame value with two dimensions | a matrix per frame, for heat maps | labels for each dimension |
| Trajectory scalar | one value | the number of frames it covers |
| Trajectory matrix, such as a covariance | a matrix, up to 64 MB; larger stays in hover (W0404) | labels for each dimension |
| Trajectory value over particles or residues | one value per label; viamd can colour by it | labels, unit |
| Trajectory value per frame with one dimension, such as `pcs` | one series per label | labels, unit |
| Trajectory array not over particles, such as eigenvalues | one constant per label | labels, unit |
| Static matrix, such as `eye(3)` | a matrix | labels for each dimension |
| bool | as an int, 0 or 1, in any of the forms above | — |
| Histogram, rdf or autocorrelation | a curve | bin edges, or lags |
| Point cloud, from `sdf` or `density` | its points, under `/points/` (`md_point_cloud_from_attributes`): no volume | — |
| Volume, from `volume(cloud)` | a grid, `float[nx][ny][nz]` | `/origin`, `/basis`, `/bulk`, `/samples` |
| `set`, static or frame, and a frame-stage array of sets, `set[?]` | a selection under its name; a frame-stage one is a recipe, evaluated for the frame being shown |  |
| Static array of sets | one selection under its name, holding the array: filters use the name for the union, or name\[i\] | labels |
| Three dimensions or more, but a volume, `str`, `range`, tuples, drawings | not published; shown in hover |  |

- A published frame value has the same shape in every frame, since it is stored as a series; one whose length changes is not published (W0401). A matrix of truths, such as `contacts(residue)`, is stored as the frames each pair is true in, for the pairs true in some frame, a bit per frame, rather than as the whole matrix at every frame: a contact map over a run costs the pairs ever in contact, not every pair, and how often a pair is in contact over any frames, a plot period's, is counted from those bits. One that a value over the frames reads is kept so too: `mean`, `sum`, `any` and `all` of it with `axis='frame'` are counted from the bits, over every frame and over a period's, and whatever else reads it gets its frames made from them. Selections are the exception: a set or array of sets whose length changes per frame, such as `residue(within(5.0, of=particle(resname='GTP')))`, is published as a recipe. It holds no values; representations and filters evaluate it for the frame they show. Other values whose length changes are not published, until they are reduced with `len` or another reduction.
- A published per-frame value that would take more than 64 MB over the whole run, 16 million values, gives W0404 with its size. It is usually an intermediate missing its `_`.
- Beside `script/<name>` go `/labels`, the labels of a value's first dimension (`CA/ALA1`), `/column_labels` those of a matrix's second, or the components a builtin names (`phi`, `psi`, `omega` for `backbone_angles`), and for a frame value of floats with one dimension of two or more, its summary over them at each frame: `/mean`, `/variance` in the unit squared, and `/extent`, the least and the greatest. A periodic value is summarized around its circle, as `/period` and `/seam` beside it describe: the circular mean, NaN when the directions cancel, the square of the circular standard deviation, and the shortest arc holding every value, which may run past the period's end. Missing values are left out.
- Each published value has a fingerprint of what it depends on, so an edit re-evaluates only what it feeds.
- viamd's stored selections are static sets in the script, read-only. Filters see published names and stored selections, never private names.

```python
# on P
ca    = particle(name='CA')                          # published: a selection
_p    = particle.xyz                                 # private
fl    = sqrt(sum(var(_p, axis='frame'), axis=1))       # published: 153 values, one per particle
ends  = distance(ca[0], ca[14])                        # published: a series of 38 values
h     = histogram(ends, axis='frame', bins=32, range=(0.0, 50.0))   # published: a curve with its bin edges
_c    = ca.xyz
dm    = distance(_c[:, None], _c[None, :])             # -> float[15][15] Å, frame: a matrix per frame
```

```python
# on P
ca   = particle(name='CA')
ends = distance(ca[0], ca[14])
near = residue(within(5.0, of=ca[0]))
rows = distance(near.com, ca[0])                       # warning W0401 -> float[?] Å, frame: not published; ends and near are
n_in = sum(rows < 4.0)                                 # -> int, frame: reduced from it, so published
```

## Drawing: what hover shows

Hovering an expression in the editor draws its value in the 3D view, at the frame being shown. A value is drawn by its type, unless a built-in or a `def` attached a drawing with `shown`. Hover evaluates a value of at most 16 million entries, 64 MB; a larger one, such as the matrix of every pair of protein and water particles, shows its type and size and is not computed.

| Value | Drawn as |
| --- | --- |
| `set` | its particles highlighted |
| An array of sets | each set highlighted, the hovered element emphasized |
| A point, or points: `float[3]` Å or `float[n][3]` Å | dots |
| A number per particle or per residue | the particles or residues coloured by value |
| `bond(...)` | the bonds |
| `angle`, `dihedral` | an angle its two arms and an arc at the vertex; a dihedral the two planes and the arc between them |
| `within(r, of=x)` | a sphere of radius r around each point of x, and the particles inside highlighted |
| `attr(path)` of an energy term of groups | the groups it is of, each in a colour of its own: `Coul-SR:Protein-SOL` as Protein and SOL, `T-Protein` as Protein (see Groups). Of a pattern every group its terms name, once each, or of the hovered member its groups. A name bound to it draws as it does. Known from the path, so nothing is evaluated |
| anything else | nothing; hover shows the value as text |

`shown(x, d)` is `x`, with `d` drawn when it is hovered. Its type, unit, stage and pass are `x`'s, and published values are computed exactly as without it: `d` is evaluated only for hover, at the frame being shown, so a drawing costs evaluation nothing. A name bound to `shown(...)`, and a call of a `def` that returns it, are drawn with `d`; passing the value through names and returns keeps its drawing, and any operation on it gives a new value, drawn by its type. Hover draws the hovered expression's own drawing only; its inputs show theirs when their spans are hovered.

| Primitive | Draws |
| --- | --- |
| `marker(p: point)` | a point, marked |
| `line(a: point, b: point, text=None)` | a segment, labelled at its middle when `text=` is given: a number that maps with the points, or one string |
| `arrow(a: point, b: point)`, `arrow(a: point, direction=v, length=r)` | a segment with a head; the second form starts at a and runs r along v |
| `sphere(c: point, r)` | a sphere of radius r |
| `arc(c: point, a: point, b: point, text=None)` | the angle at c from a to b, labelled when `text=` is given |
| `disk(c: point, n, r)` | a disk of radius r through c, with normal n: a plane |
| `text(p: point, x)` | text at p: a number with its unit, which viamd formats as it formats values, or a `str` |
| `highlight(s: set)` | a set's particles |

- A primitive's value is a `drawing`. Primitives broadcast like elementwise functions, so an array of points gives an array of drawings, `drawing[433]`, and `+` combines drawings elementwise. A `def` with kinds maps, so `distance(res_a, vlb, between='closest')` draws 433 lines.
- Lengths are in Å: a bare number for `r` or `length=` is read as Å, as a radius is for `within`. A segment from a to b runs to b's nearest image, as `displacement` does, so no line spans the box.
- A drawing has the stage of its inputs and may be later than the value it is attached to; it is drawn for the frame being shown.
- Drawings carry no colours or styles: viamd draws them in its own, and emphasizes the hovered element of an array.
- Hover draws at most 10,000 primitives. Above that it draws the hovered element only, and says how many were left out.
- Of spheres it draws at most 1,000, so `within(3, of=protein)` stays readable and cheap; the particles inside are all highlighted. Past 1,000 it draws 1,000 spread over them, a different 1,000 at each frame, so playing shows them all in turn; the same frame always draws the same ones.
- A drawing is never published; a top-level name bound to one is shown in hover only.

```python
# on T
gtp   = particle(resname='GTP')                                # -> set
vlb   = particle(resname='VLB')                                # -> set
mg    = particle(resname='MG')                                 # -> set
res_a = residue(chain='A', kind='amino_acid')                  # -> set[433]
d     = distance(gtp.com, vlb.com)                               # -> float Å, frame: drawn as a labelled line
dc, i, j = closest_pair(gtp, vlb)                                # -> float Å and int and int: points parameters take sets
l     = line(gtp.com, vlb.com, text=d)                           # -> drawing, frame
both  = l + sphere(mg, 3.0)                                      # -> drawing, frame: 3.0 is read as Å
dd    = shown(d, both)                                           # -> float Å, frame: hover draws the line and the sphere
spokes = line(res_a.com, vlb.com)                                # -> drawing[433], frame: one line per residue
tag   = text(vlb.com, 'VLB')                                   # -> drawing, frame
nv    = normal(vlb)                                              # -> float[3]: hover draws an arrow from VLB's centre
bad   = arrow(gtp, vlb.com)                                      # error E0302: GTP has 32 particles; write .com
```

A script draws exactly as the prelude does:

```python
# on P
def end_to_end(s: set):
    """The distance from the first to the last particle, drawn with both ends marked."""
    a = s[0]
    b = s[-1]
    r = distance(a, b)
    return shown(r, line(a, b, text=r) + marker(a) + marker(b))

ca = particle(name='CA')                                       # -> set
e  = end_to_end(ca)                                              # -> float Å, frame: published as a series; hover draws it
```

## Index of functions

Every name a script reads without binding it, with how it is called, what it gives and a line on what it is. An editor shows the same of the name under the cursor (`md_vial_doc`). The sections above say the rest: what the parameters mean, how the arguments map and broadcast, and examples. A parameter written `name: kind` takes that kind of its argument and maps over what is left of it (see Mapping a def over arrays); one written `name=value` may be left out.

<!-- vial:index:begin, generated from src/vial/builtins.c and src/vial/prelude.vial: VIAL_REFERENCE_UPDATE=1 md_unittest --filter=vial_spec.index_matches -->

### Selectors

| Written | Gives | What it is |
| --- | --- | --- |
| `particle(name=, element=, kind=, type=, resid=, resname=, chain=, scope=, role=, hybridization=, aromatic=, metallic=, hydrogens=, formal_charge=)` | `set` | the particles that match: atoms, beads and virtual sites; given sets, their particles as one set |
| `atom(name=, element=, type=, resid=, resname=, chain=, scope=, role=, hybridization=, aromatic=, metallic=, hydrogens=, formal_charge=)` | `set` | particle(kind='atom') |
| `bead(name=, element=, type=, resid=, resname=, chain=, scope=, role=, hybridization=, aromatic=, metallic=, hydrogens=, formal_charge=)` | `set` | particle(kind='bead') |
| `residue(name=, kind=, chain=, id=, scope=, role=, gap=, resolved=, ss=)` | `set[n]` | one set per residue |
| `part(name=, kind=, chain=, scope=)` | `set[n]` | one set per part: a piece of a molecule by its bonds |
| `polymer(name=, kind=, chain=, scope=)` | `set[n]` | one set per polymer strand, whole over the breaks of its chain |
| `molecule(name=, chain=, scope=)` | `set[n]` | one set per molecule: what the bonds hold together, or a topology's molecule |
| `chain(id=, scope=)` | `set[n]` | one set per author chain id; one set by one id |
| `tail(scope=)` | `set[n]` | one set per tail of a lipid |
| `head(scope=)` | `set[n]` | one set per head of a lipid |
| `ring(kind=, scope=, size=, pucker=)` | `set[n]` | one set per ring of the bonds, 3 to 7 atoms |
| `group(name=, scope=, role=)` | `set[n]` | one set per named group of the data or the user; one set by one name |
| `fragment(name=, scope=)` | `set[n]` | one set per chemical piece of a molecule, by its name |

### Predefined sets

| Written | Gives | What it is |
| --- | --- | --- |
| `protein` | `set` | the particles of the peptide parts |
| `nucleic` | `set` | the particles of the nucleic acid parts |
| `water` | `set` | the particles of the waters |
| `ion` | `set` | the particles of the ions |
| `lipid` | `set` | the particles of the lipids |
| `backbone` | `set` | particle(role='backbone') |
| `sidechain` | `set` | the amino acids' share of particle(role='side') |
| `nucleobase` | `set` | particle(role='base') |
| `nucleoside` | `set` | the nucleotides' share of particle(role='side') |
| `system()` | `set` | every particle, whatever the scope |

### Particle properties

| Written | Gives | What it is |
| --- | --- | --- |
| `mass(s)` | `float[n] u` | the mass of each particle of a set |
| `charge(s)` | `float[n] e` | the charge of each particle of a set |
| `element(s)` | `str[n]` | the element of each particle of a set |
| `name(s)` | `str[n]` | the name of each particle of a set |
| `bfactor(s)` | `float[n] Å²` | the file's B-factor of each particle of a set |
| `kind(s)` | `str[n]` | atom, bead or virtual, of each particle of a set |
| `type(s)` | `str[n]` | the force field's type of each particle of a set |
| `hybridization(s)` | `str[n]` | sp, sp2 or sp3, of each particle of a set; '' where it has none |
| `aromatic(s)` | `bool[n]` | whether each particle of a set is in an aromatic ring |
| `metallic(s)` | `bool[n]` | whether each particle of a set is of a metallic phase |
| `hydrogens(s)` | `int[n]` | the hydrogens attached to each particle of a set, explicit and implicit |
| `formal_charge(s)` | `int[n]` | the formal charge of each particle of a set |
| `weight(p, weights='mass')` | `float[n]` | one weight per point, as weights= means it everywhere: masses, ones for None, or the array given |

### Geometry

| Written | Gives | What it is |
| --- | --- | --- |
| `com(s: points, weights='mass')` | `float[3] Å` | the centre of mass, periodic-aware; of geometry with weights=None; maps over an array of sets |
| `displacement(a: point, b: point)` | `float[3] Å` | b minus a, by the minimum image |
| `closest_pair(p: points, q: points, distinct=False)` | `(float Å, int, int)` | the shortest distance from a point of p to a point of q, and the two points' indices |
| `farthest_pair(p: points, q: points, distinct=False)` | `(float Å, int, int)` | the longest distance from a point of p to a point of q, and the two points' indices |
| `angle(a: point, b: point, c: point)`, `angle(points)` | `float °` | the angle at b; or of three points stacked along a last dimension, float[3][3] or set[3] |
| `dihedral(a: point, b: point, c: point, d: point)`, `dihedral(points)` | `float °` | the dihedral about b-c, in (-180, 180]; or of four points stacked along a last dimension |
| `pucker(r: set)` | `(float Å, float °, float °)` | a ring's Cremer-Pople amplitude Q, theta and phase |
| `backbone_angles(r: set)` | `float[3] °` | phi, psi and omega of the residue a set is in |
| `pseudorotation(r: set)` | `(float °, float °)` | a furanose's phase P and amplitude, after Altona and Sundaralingam |
| `contacts(a, b=None, surface_distance=1.0, cutoff=None, bond_separation=4)` | `bool[n][m]` | whether each set of a touches each set of b: surfaces within surface_distance, or centres within cutoff |
| `within(r, of)` | `set, frame` | the scope's particles within r of any particle or point of `of`, which is always written of= |
| `fit(p: points, ref: points, on=None, weights=None)` | `float[n][3] Å` | p superposed onto ref, by the particles in on= |

### Reductions

| Written | Gives | What it is |
| --- | --- | --- |
| `sum(a, axis=None, by=None)` | `the dimensions not reduced` | the sum over every dimension, over axis=, or in groups by= |
| `mean(a, axis=None, by=None)` | `the dimensions not reduced` | the mean; circular for a periodic value |
| `min(a, axis=None, by=None)`, `min(a, b)` | `the dimensions not reduced` | the least value; of two arguments, the lesser of each pair |
| `max(a, axis=None, by=None)`, `max(a, b)` | `the dimensions not reduced` | the greatest value; of two arguments, the greater of each pair |
| `std(a, axis=None, by=None)` | `the dimensions not reduced` | the standard deviation; circular for a periodic value |
| `var(a, axis=None, by=None)` | `the dimensions not reduced` | the variance, in the unit squared |
| `any(a, axis=None, by=None)` | `bool` | whether any is true; of an array of sets, their union |
| `all(a, axis=None, by=None)` | `bool` | whether all are true; of an array of sets, their intersection |
| `argmin(a, axis=None, by=None)` | `int` | the position of the least value along the reduced dimension |
| `argmax(a, axis=None, by=None)` | `int` | the position of the greatest value along the reduced dimension |
| `len(a)` | `int` | the extent of an array's first dimension: how many sets, not how many particles |
| `count(s)` | `int` | the number of particles in a set, or in each set of an array |
| `prod(a, axis=None, by=None)` | `the dimensions not reduced` | the product, of numbers without a unit |
| `median(a, axis=None, by=None)` | `the dimensions not reduced` | the middle value |
| `percentile(a, q, axis=None, by=None)` | `the dimensions not reduced` | the q-th percentile, q from 0 to 100, interpolated as NumPy's default |

### Math

| Written | Gives | What it is |
| --- | --- | --- |
| `abs(x)` | `as x` | the absolute value |
| `floor(x)` | `as x` | rounded down |
| `ceil(x)` | `as x` | rounded up |
| `round(x)` | `as x` | rounded to the nearest whole number |
| `clip(x, lo, hi)` | `as x` | x kept within lo and hi |
| `sqrt(x)` | `float` | the square root, with the unit's |
| `exp(x)` | `float` | e to the power of x, a value without a unit |
| `log(x)` | `float` | the natural logarithm of a value without a unit |
| `log10(x)` | `float` | the logarithm to base 10 of a value without a unit |
| `sin(x)` | `float` | the sine of an angle; a number without a unit is in degrees |
| `cos(x)` | `float` | the cosine of an angle; a number without a unit is in degrees |
| `tan(x)` | `float` | the tangent of an angle; a number without a unit is in degrees |
| `asin(x)` | `float °` | the angle whose sine is x |
| `acos(x)` | `float °` | the angle whose cosine is x |
| `atan(x)` | `float °` | the angle whose tangent is x |
| `atan2(y, x)` | `float °` | the angle of the point (x, y) |
| `dot(u, v)` | `float` | the sum of products over the last dimension, row by row: NumPy's vecdot |
| `cross(u, v)` | `float[3]` | the cross product over a last dimension of 3, row by row |
| `norm(v, axis=-1)` | `float` | the length over a dimension |
| `normalize(v)` | `as v` | v divided by its length over the last dimension |
| `where(c, a, b)` | `as a and b` | a where c is true, b elsewhere |
| `unitless(x)` | `as x, without a unit` | x without its unit, on purpose: the number in VIAL's unit |
| `float(x)` | `float` | the same values as floats, keeping the unit |
| `int(x)` | `int` | the same values as ints, truncated toward zero, keeping the unit |
| `pi` | `float` | 3.1415927 |

### Arrays

| Written | Gives | What it is |
| --- | --- | --- |
| `diff(a, axis=0)` | `one shorter along axis` | the differences of neighbours along a dimension |
| `cumsum(a, axis=0)` | `as a` | the running sum along a dimension |
| `sort(a, axis=-1)` | `as a` | the values along a dimension in ascending order |
| `argsort(a, axis=-1)` | `int, as a` | the positions that would sort a along a dimension |
| `zip(a, b)` | `pairs` | Python's: pairs the elements of a and b in order, for a comprehension |
| `range(n)` | `int[n]` | Python's: the positions 0 to n - 1 |
| `common(a, b, match='id')` | `(set[k], set[k])` | the elements of a and b that match, as two arrays in a's order |
| `label(a, axis=0)` | `str[n]` | the labels of a dimension |
| `spread(values, groups, combine=None)` | `one value per particle` | each particle of a group given that group's value, the reverse of by= |
| `missing_where(c, x)` | `as x, | missing` | x with the entries where c is true marked missing |
| `valid(x)` | `bool, as x` | true where x is present |
| `filled(x, v)` | `as x` | x with its missing entries replaced by v |
| `zeros(shape, unit=None)` | `float, of shape` | zeros of a shape: an int, a tuple of ints or shape(a) |
| `ones(shape, unit=None)` | `float, of shape` | ones of a shape |
| `full(shape, value, unit=None)` | `float, of shape` | a value repeated over a shape |
| `zeros_like(x)` | `as x` | zeros of x's dtype, shape, unit and descriptions |
| `ones_like(x)` | `as x` | ones of x's dtype, shape, unit and descriptions |
| `shape(a)` | `int[k]` | a's extents, which remember what each dimension runs over |
| `linspace(lo, hi, n)` | `float[n]` | n values from lo to hi, both included |
| `arange(lo, hi, step=1)` | `float[n]` | the values from lo up to hi, a step apart |
| `eye(n)` | `float[n][n]` | the n by n identity matrix |
| `reshape(a, shape)` | `of shape` | the same values in a new shape of as many elements; -1 infers one extent |
| `flatten(a)` | `one dimension` | the values of a in one dimension |
| `concatenate(arrays, axis=0)` | `joined along axis` | the arrays of a tuple or a list joined along an existing dimension |

### Linear algebra

| Written | Gives | What it is |
| --- | --- | --- |
| `covariance(x, axis=0)` | `float[n][n]` | the covariance of the n values of x over a dimension or the frames |
| `eigh(m)` | `(float[n], float[n][n])` | the eigenvalues, ascending, and the eigenvectors in the columns, of a symmetric matrix |
| `trace(m)` | `float` | the sum of the diagonal of a square matrix |
| `det(m)` | `float` | the determinant of a square matrix |
| `inv(m)` | `float[n][n]` | the inverse of a square matrix |
| `solve(m, b)` | `as b` | the x of m x = b, for a square matrix m |

### Patterns, bonds and attributes

| Written | Gives | What it is |
| --- | --- | --- |
| `smiles(pattern, scope=None, level='molecule', mode='unique')` | `set[k]` | one set per match of a SMILES pattern |
| `smiles_atoms(pattern, scope=None, level='molecule', mode='unique')` | `set[k][w]` | one particle per pattern atom of each match, in pattern order |
| `bond(s=None, kind='covalent', order=None, origin=None)` | `set[n][2]` | per bond with both ends in s, its two particles; bare, every bond the system stores |
| `formed(s=None, tolerance=0.1, breakable=['file', 'inferred'])` | `set[?][2], frame` | the bonds of the frame that the system does not have, with an atom in s |
| `broken(s=None, tolerance=0.1, breakable=['file', 'inferred'])` | `set[?][2], frame` | the system's bonds that the frame has broken, with an atom in s |
| `attr(path, of=None)` | `as the attribute` | an attribute of the run by its path, or a per-particle one by its name with of= |
| `mcs(structures, match='element', least=0.5)` | `set[k][w]` | which particles of each structure play the parts of which of the first: their largest common substructure |

### Frames

| Written | Gives | What it is |
| --- | --- | --- |
| `histogram(x, axis='frame', bins, range, density=False)` | `float[bins], trajectory` | the counts of x in bins over range, over the frames |
| `rdf(a, b, cutoff, bins=None)` | `float[bins], trajectory` | the radial distribution function of b about a, from 0 to cutoff or over lo..hi |
| `sdf(structures, target, extent, samples=4, ref=None, weights=None, sigma=None)` | `point_cloud[nx][ny][nz] count/Å³, trajectory` | target's points about the structures, each fitted every frame onto the reference |
| `density(points, samples=4, box=None, weights=None, sigma=None)` | `point_cloud[nx][ny][nz] count/Å³, trajectory` | the points in a box, or over the unit cell |
| `volume(cloud, samples=None, sigma=None)` | `float[nx][ny][nz] count/Å³, trajectory` | a point cloud's volume on a grid of samples per Å, smoothed by sigma; by default the cloud's own |
| `smooth(x, n)` | `as x, per frame` | the mean of x over a centred window of n frames, n odd; circular for a periodic value |
| `derivative(x)` | `as x per ps, per frame` | the change of x over time, by central differences; the short way round for a periodic value |
| `autocorrelation(x, max_lag)` | `float[max_lag + 1], trajectory` | the autocorrelation of x over the frames, 1 at lag 0 |
| `fold(step, x, init, skip=True, axis='frame')` | `as init, per frame; [n] and init's shape along axis=0` | one state stepped over the frames in order, or along the first dimension of x: step(state, value) gives the next state |
| `at(x, frame=None, time=None)` | `as x, static` | x at frame k, or at the frame closest to a time, read once before the other frames |
| `time()` | `float64 ps, frame` | the time of the frame |
| `frame()` | `int, frame` | the number of the frame, from 0 |

### Drawing

| Written | Gives | What it is |
| --- | --- | --- |
| `shown(x, d)` | `as x` | x, with the drawing d shown when it is hovered |
| `marker(p: point)` | `drawing` | a point, marked |
| `line(a: point, b: point, text=None)` | `drawing` | a segment, labelled at its middle with text= |
| `arrow(a: point, b: point=None, direction: point=None, length: float=None)` | `drawing` | a segment with a head, from a to b, or from a along direction= for length= |
| `sphere(c: point, r: float)` | `drawing` | a sphere of radius r |
| `arc(c: point, a: point, b: point, text=None)` | `drawing` | the angle at c from a to b, labelled with text= |
| `disk(c: point, n: point, r: float)` | `drawing` | a disk of radius r through c with normal n: a plane |
| `text(p: point, x)` | `drawing` | text at p: a number with its unit, or a string |
| `highlight(s: set)` | `drawing` | a set's particles, highlighted |

### Properties

| Written | Gives | What it is |
| --- | --- | --- |
| `T` | `the dimensions reversed` | a.T: an array with its dimensions reversed |
| `xyz` | `float[n][3] Å` | s.xyz: a set's positions; coordinates themselves on coordinates |
| `x` | `float[n] Å` | s.x: the first component of the positions |
| `y` | `float[n] Å` | s.y: the second component of the positions |
| `z` | `float[n] Å` | s.z: the third component of the positions |

### Kinds

| Written | Gives | What it is |
| --- | --- | --- |
| `set` |  | a parameter's kind: one set per call |
| `point` |  | a parameter's kind: one position, float[3], or a set of one particle |
| `points` |  | a parameter's kind: positions, float[n][3], one set as its particles' positions, or one point |
| `bool` |  | a parameter's kind: one element |

### Prelude

| Written | Gives | What it is |
| --- | --- | --- |
| `distance(a, b=None, between=None)` |  | The distance between two points, or with between= the closest or farthest approach of two groups of points. |
| `centroid(s)` |  | The centre of geometry: com(s, weights=None). |
| `gyration(p: points, weights='mass')` |  | The radius of gyration of a group of points, by mass unless weights= says otherwise. |
| `normal(p: points)` |  | The direction of least spread of a group of points: the normal of their plane. |
| `planarity(p: points)` |  | The RMS distance of a group of points from their plane of least spread; 0 for a flat ring. |
| `shape_weights(p: points, weights='mass')` |  | How linear, planar and isotropic a group of points is: three numbers that sum to 1. |
| `rmsd(p: points, ref: points, on=None, weights=None, superpose=True)` |  | The root mean square deviation of p from ref, after superposing p on ref unless superpose=False. |
| `rmsf(p: points, superpose=True)` |  | Each particle's root mean square fluctuation about its mean position over the frames. |
| `previous(x, n=1)` |  | x from n frames back; missing in the first n frames. |
| `cumulative(x, op='sum')` |  | The running sum, min or max of x over the frames. |
| `ema(x, alpha)` |  | The exponential moving average of x over the frames. |

<!-- vial:index:end -->

## Diagnostics: every code, its message and its fix

Codes are stable: E for errors, W for warnings, R for errors found while evaluating a frame. The hundreds group them: 01 syntax, 02 names and calls, 03 types and shapes, 04 stages and outputs, 05 units, 06 selections and pairing, 07 v1 spellings, 08 unsupported constructs. Where a call is both an unknown name and a v1 spelling, such as `residue(1:4)`, E0701 is reported, since it says more. The parser recognizes v1 call forms such as residue(1:4), whose colon is not Python, so they reach E0701 rather than E0101.

| Code | When | Message, as an example | Fix offered |
| --- | --- | --- | --- |
| E0101 | Unexpected token | unexpected `)` |  |
| E0102 | Unclosed bracket or string | `(` opened on line 3 is never closed |  |
| E0103 | Inconsistent indentation | this line is indented by 3 spaces; the block uses 4 |  |
| E0104 | Nesting too deep: more than 100 levels of brackets, blocks and prefix operators, or an expression more than 1000 operations deep | this nests more than 100 levels deep |  |
| E0201 | Unknown name | `centre` is not defined | `com` |
| W0201 | A name that shadows a built-in | `residue` now names a variable | another name |
| E0202 | A keyword the function does not take | chains have no name; they take `id` | `chain(id='A')` |
| E0203 | A second positional argument | `residue` takes one positional argument; `'LYS'` is the second | `name='LYS'` |
| E0204 | Wrong number of arguments | `angle` takes 3 points; it got 2 |  |
| E0205 | A positional value the selector does not take | `chain` takes an id string, not a position | `chain[0]` |
| E0206 | A keyword value, a pattern or an attribute path the function does not know | 'amino' is not a residue kind; `C(=O` is not a SMILES pattern; the run has no attribute `edr/Kinetic` | kind='amino\_acid' |
| E0207 | A chain where the data gives no chain ids | P gives no chain ids; chains are labels of the data and never inferred | `part(kind='polymer')` |
| E0208 | A type or a B-factor where the data gives none | T gives no force-field types; they come from a topology and are never inferred |  |
| E0301 | Shapes that do not broadcast | `float[433]` and `float[433][3]` do not broadcast | `d[:, None]` |
| E0302 | Not a point: an int, or a set that may hold several particles | `distance` needs a point; `residue(id=1..4)` holds 4 sets of several particles | `.com` or `between='closest'`; `particle[12]` for an int |
| E0303 | A condition on an array | `if` needs one bool; this is `bool[442]` | `where(...)` |
| E0304 | A position outside a static extent | position 433 is outside `[433]` |  |
| E0305 | A top-level name bound twice | `n` is already bound on line 2 |  |
| E0306 | `spread` on overlapping groups without `combine=` | 12 groups share particles | `combine='mean'` |
| E0307 | `reshape` to a different number of elements | 1,299 values do not fill 1,200 |  |
| E0308 | A seventh dimension | the result would have 7 dimensions; the limit is 6 |  |
| E0309 | `concatenate` of arrays whose other extents differ | `[4][3]` and `[4][2]` differ in dimension 1 |  |
| E0310 | A matrix function on a matrix that is not square | `eigh` needs a square matrix; this is `float[433][3]` |  |
| E0311 | A set index, by=, spread, fit(on=), common or particle(x) on an array with no particle description | zeros((10,)) has no dimension over particles | zeros(shape(res\_a)) |
| E0312 | An annotation that is not a kind, or a return annotation | str is not a parameter kind; the kinds are set, point, points, float, int and bool | remove it |
| E0313 | An argument that does not fit its parameter's kind | r: set got float\[433\]\[3\], which is not a set |  |
| E0314 | A static assert that fails | cumulative: op= takes 'sum', 'min' or 'max'; got 'avg' | the assert's message |
| E0315 | A fold step whose result differs from init in dtype, shape or unit | step returns float\[3\] Å; init is float Å |  |
| E0316 | An axis the array does not have | axis=2 on float\[433\]\[3\] | axis=1 |
| E0317 | is on a value that is not static | is compares static values; d changes per frame | == |
| E0318 | The coordinates of an array of sets whose sizes differ, or what a def mapped over them gives per set | `res_a` holds 433 sets of 4 to 14 particles; their positions do not form one array | `particle(res_a).xyz`, or a def with a `points` parameter |
| E0319 | An operator, a property or a call on a value it does not take | `+` takes numbers; this is str and int. `angle` is float here, not a function: line 2 bound the name, which hides the built-in | |
| E0320 | Structures of an sdf that are not alike, particle by particle | the structures of `sdf` are fitted particle by particle; structure 1 has 10 particles and the first 13 |  |
| E0321 | Structures with too little in common to pair: mcs, or a kind of an sdf | the two have 13 heavy atoms in common, of 32 and 59; least=0.5 asks for 16 | least= |
| W0401 | A top-level value, other than a selection, whose length changes per frame: it is not published | `d_near` has a different length in each frame, so it is not published: a series needs one shape | a reduction, or `_d_near` |
| E0401 | A filter that needs the trajectory, or the coordinates where there are none | a filter picks at one frame; this needs the trajectory |  |
| E0402 | A value from another system not pinned to a frame | values from `crystal` need a frame | `at(..., frame=0)` |
| E0403 | A top-level `if` on a value that changes per frame | the condition changes per frame; outputs cannot | `where(...)` |
| W0404 | A published per-frame value over 64 MB for the run, but a matrix of truths, kept as its entries ever true | `dm` takes 2.1 GB over 22,000 frames | `_dm` |
| E0404 | at() of a value that depends on other frames | mean\_e is a trajectory value; at() reads one frame |  |
| E0405 | at() past the last frame, or at a time outside the run | frame 500 of a run with 38 frames; 1e+09 ps is outside the run, which runs from 0 to 100 ps |  |
| E0406 | A volume or an rdf inside a comprehension or a def mapped over groups | `sdf` is added up over the frames at the top level; an array of volumes is not supported yet |  |
| W0405 | A value that may be missing in some frames | near\[4\] is missing in frames with fewer than five residues nearby | none; the series shows gaps |
| W0406 | More than three passes over the trajectory | pcs2 is pass 4; each pass reads every frame again |  |
| W0407 | A volume of more than 512³ voxels: sampled coarser | 13,824,000,000 voxels at 4 samples per Å are more than 512³; it is sampled at 0.853 per Å, 512×512×512 | a smaller extent, or fewer samples |
| W0408 | mcs gave up before it was sure of the largest in common | the search gave up before it was sure: 130 heavy atoms in common is the most it found |  |
| W0409 | `at()` of a value that is the same in every frame, at the top level | a set is the same particles in every frame, so at() of it is the set; its positions at that frame are at(bb.xyz, ...) | `bb.xyz` |
| W0410 | A reduction of one value per frame without `axis=`, at the top level: it reduces nothing | `mean` of one value is the value itself: the frame is only reduced when named, mean(d, axis='frame') | `mean(d, axis='frame')` |
| W0501 | Units that do not match | adds Å to degrees; the result's unit becomes unknown | `unitless(...)` |
| E0502 | A unit string that md_unit cannot read | `'kJ/mool'` is not a unit |  |
| W0504 | `pi`, or a float whose units cancelled, in `sin`, `cos` or `tan` | `sin` takes a number without a unit in degrees; for radians multiply it by 1 rad, or by 1 deg to say that degrees are meant | `(pi / 2) * 1 rad` |
| W0601 | A selector that matches nothing in its scope, or a particle name no particle has; set algebra such as a and b never warns | `residue(id=250)` is not among this group's 241 particles | `residue('GTP')` for `residue['GTP']` |
| W0602 | `particle(resid=...)` with an id in several chains | `resid=501` matches chains A and B; the merge would hide it | `chain='A'` |
| W0603 | Groups with no values in `by=` | 15 residues have no values in `_z` | a narrower group |
| W0605 | Equal extents that describe different units, paired by position | pairs the 433 residues of chain A with the 433 of chain B by position | common(a, b, match='id') |
| W0607 | An unannotated argument over the same units as a dimension the call maps over | cutoff is float\[433\] over the residues of chain A, and the call maps over them; it is passed whole, so the result is bool\[433\]\[433\] | cutoff: float |
| W0608 | A minimum of distances that pairs every point with itself, so it is zero | each of the 433 centres is its own nearest | `closest_pair(c[:, None], c, distinct=True)` |
| W0609 | A particle name, or a position in `.particle[i]`, that some sets lack, or a name they hold twice: their entries are missing | a particle named 'CB' is one per set in 403 of 433 sets; 30 have none, and their entries are missing |  |
| W0610 | Contacts by surface distance of atoms of no known element, whose van der Waals radius is a placeholder | 40 of the 40 particles are of no element known, so their van der Waals radius is a placeholder of 1.0 Å | `cutoff=` |
| W0611 | Contacts by bond separation in a system without bonds, which leaves nothing out | the system has no bonds, so bond\_separation leaves nothing out: neighbours along a chain are in contact | `bond_separation=0` |
| W0612 | `bond()[i]`, the covalent bonds numbered among themselves, where the system's bond i is `bond[i]` | bond() is the covalent bonds, numbered among themselves; the system's bond 4 is bond[4] | `bond[4]`, or `bond(kind='covalent')[4]` |
| E0701 | A v1 spelling | `residue(1:4)` is v1; positions are subscripts | `residue[0:4]` |
| E0801 | A construct not supported yet | `while` is not supported yet; calling a def that came as an argument is not supported yet |  |
| E0802 | Recursion | `walk` calls itself |  |
| E0803 | A construct never supported | classes are not part of VIAL; `__all__` is not part of VIAL |  |
| R0101 | A position outside a dynamic extent | frame 12: position 5 is outside `[4]` |  |
| R0102 | An integer result outside 32 bits | sum over frames is 3,118,402,117, more than int holds | sum(float(x)) |
| R0103 | Extents known only when evaluating that do not fit together, such as two per-frame lengths that do not broadcast | frame 7: extents 12 and 9 do not broadcast |  |
| R0104 | `at()` of a frame the run does not have | at() reads frame 120, which the run does not have |  |
| R0105 | A value larger than the evaluation's limit, 2^28 elements by default | a value of 3,000,000,000 elements; the limit is 268,435,456 |  |
| R0106 | Values kept at every frame for what reads them over the frames, past the evaluation's budget, 1 GB by default (md\_vial\_eval\_desc\_t.series\_budget): the largest is not kept, and what reads it fails | 7.0 GB over 10,000 frames, kept for what reads it over them: more than the 1.0 GB the evaluation keeps | a reduction per frame first, such as `sum(x, axis=1)` |

```python
# on T
residue(1:4)                                            # error E0701
residue(protein, 'ALA')                                  # error E0203
angle(particle(resname='GTP'), particle(resname='GDP'))   # error E0204
centre(particle(resname='GTP'))                       # error E0201
distance(residue(id=1..4, chain='A'), particle(name='MG'))   # error E0302: residues of several particles are not points
if distance(residue(chain='A').com, particle(resname='VLB').com) < 5.0:   # error E0303
    pass
if distance(particle(resname='GTP').com, particle(resname='GDP').com) < 5.0:   # error E0403
    pass
class Foo:                                              # error E0803
    pass

def walk(n):
    return walk(n - 1)                                  # error E0802

m = smiles("O=P(O)(O)O")
x = spread(count(m), m)                                 # error E0306: the phosphates of GTP share bridging oxygens
n = rmsd(particle(name='CA', resid=1..4, chain='A'), particle(name='CB', resid=1..4, chain='A'))   # warning W0605: particle 0: CA against CB
residue = 5                                           # warning W0201: last, so the lines above still see the selector
r5 = residue(id=5)                                    # error E0319: residue is int here, not a function; the line above bound the name
```

```python
# on P
ca = particle(name='CA')
_near = residue(within(3.0, of=ca[0]))               # -> set[?], frame
r = distance(_near[4].com, ca[0])                       # warning W0405; R0101 and a missing value in frames where fewer than five residues are that close
```
