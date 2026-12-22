# VIAL design notes

Why VIAL is as it is: the decisions that are not obvious from the reference, what was rejected, and what is known to be unfinished. The guide (`vial_guide.md`) teaches the language and the reference (`vial_reference.md`) defines it; neither argues. Where this file and the implementation disagree, the implementation is right and this file is stale.

## Where things are

| Stage | Files in `src/vial` | Does |
| --- | --- | --- |
| lex, parse | `lex.c`, `parse.c`, `ast.h` | Python's surface: tokens, an AST, syntax errors E01xx |
| check | `check.c` | names: what is bound, what is unknown, what is unused |
| infer | `infer.c`, `infer_*.c` | types: dtype, shape, unit, stage. Folds static values and emits the array IR as it goes |
| passes | `passes.c` | which trajectory pass a value needs |
| evaluate | `interp.c`, `kernels*.c`, `eval.c` | the IR per frame, on arrays |
| selection | `select.c` | the selectors against an `md_system_t` |
| built-ins | `builtins.c` | **the one table**: every built-in's forms, parameters, kinds, units, result and doc line |
| public API | `src/script/md_vial.h`, `api.c` | compile, evaluate, outputs, hover, completion, documentation |

## One table of built-ins

A built-in is declared once, in `builtins.c`. Type checking binds a call against the table's parameter list, the lowering reads each argument's unit from it, completion and `md_vial_doc` read names and doc lines from it, and the reference's *Index of functions* is generated from it (`vial_spec.index_matches` fails when the two differ; `VIAL_REFERENCE_UPDATE=1` rewrites the section).

Not yet on the table: the kernels read their arguments by name and position (`arg(&ba, "r", 0)` in `kernels_builtins.c`). The names are the table's, and every reference example evaluates through them, but a renamed parameter still has to be renamed in the kernel by hand.

The reference's own tables under *Built-in functions* are still written by hand. They say more than a signature (what broadcasts, what a keyword means), so they were kept; the generated index is the part that cannot go stale.

## Units: one per dimension

Lengths are Å, times ps, angles degrees and molar energies kJ/mol, and products of those (a force is kJ/(mol·Å)). A literal in another unit is scaled once, where the checker meets it, and from there on every value of a dimension is in the same unit.

The earlier design kept each value in the unit it was written in and reconciled units at every operation. That made `d / 1 nm` return a value with a hidden scale, `0.5 nm + 2.0` mean 2.5 of something, and required a second literal syntax (`1.5 kJ/mol`) lexed as one token with its own error for the ambiguity (E0503). All three are gone.

What follows from it, deliberately:

- A bare number beside a quantity is in VIAL's unit: `0.5 nm + 2.0` is 7 Å, and `unitless(3 nm)` is 30.
- A ratio of two quantities of one dimension is a plain number: `time() / 1 ns` is the time in nanoseconds.
- A whole number stays an integer when its scaled value is whole: `10 ns` is the int 10000.

**Only four families are canonical.** Making every dimension canonical would turn an eV or a hartree into kJ/mol-per-particle, a debye into e·Å and a bar into kJ/(mol·Å³): correct and unreadable. So anything with current, with a mass that is not molar, or a pressure keeps the unit the data gave it, and is converted on request.

**`kJ/mol` and `kcal/mol` are unit names**, the only ones with a slash. The alternative, a string for every compound unit (`1.5 'kJ/mol'`), made the most common energy unit in the field the awkward one to write. Other compounds are written as strings.

**Trigonometry takes degrees for a bare number**, unlike Python's. A bare number takes the unit the operation expects, in VIAL's unit for it, and VIAL's angles are degrees: `phi < 90` and `sin(90)` read the number the same way, and `asin(1)` gives back what `sin` takes. Radians were the rule at first, which made these three functions the exception. The price is that a formula in radians, `sin(pi / 2)` or `sin(q * r) / (q * r)`, would silently be wrong. Its argument is not a bare number, though, but a pure one, `pi` or what is left where units cancel, so W0504 can say how it is read.

## Ranges, not a hierarchy

Residues, chains, parts, polymers, molecules and rings are **ranges on different scales**, and VIAL assumes no nesting among them. A molecule usually runs through many residues and may run through several chains (two chains joined by a disulfide, a covalently bound ligand); nothing says a residue holds only one molecule, or that a file's chain ids agree with what the bond graph finds.

So the language has exactly two relations between a selector and a set, and both are overlap:

| Written | Means |
| --- | --- |
| `residue(s)` | the residues that share a particle with `s`, whole |
| `s.residue`, `residue(scope=s)` | the same residues, each cut to `s` |

There is no "contained in", and no table of which level is above which. The checker used to have one, a rank per selector, and refused a dot that went upwards; it is removed, and for a set `r`, `r.chain` is simply the chains that overlap `r`, cut to it, whatever `r` is. Likewise `chain='A'` on `part`, `polymer` and `molecule` holds when *any* of the unit's residues is in chain A, where it used to ask the first.

**What still nests, in mdlib's data rather than in VIAL.** These are properties of `md_system_t` that `select.c` reads as given. Lifting them is a change to the system, not to the language:

| Assumption | Where | Consequence |
| --- | --- | --- |
| A residue is one contiguous range of atoms, and every atom is in exactly one residue | `residue.atom_offset`, `md_system_residue_atom_range` | A residue cannot be split around an insertion, and two residues cannot share an atom |
| A residue is in at most one chain | `chain.res_chain` | A chain is always a union of whole residues; a chain boundary cannot fall inside a residue |
| A part is a run of consecutive whole residues, and the parts tile the residues | `part.res_offset`, `md_system_part_residue_range`, `md_system_part_atom_range` | A part boundary cannot fall inside a residue; a part cannot be discontiguous |
| A strand is consecutive parts | the polymer selector in `select.c` | follows from the row above |

Molecules and rings are already free: a molecule is a list of atoms from the bond graph (`select.c` keeps `mol_atoms` per molecule), with no reference to residues.

The labels of parts and molecules (hover text, legends) still take the chain of the unit's first residue, since a label has to be one name.

## The dot is `scope=`

`x.sel(args)[i]` is `sel(scope=x, args)[i]`, for every selector, and that is the whole rule. `x.sel` used to have three meanings depending on what `x` and `sel` were (a view of a set, a call that merged its arguments, a per-set lookup), which the reference needed a table to explain.

- `s.particle` is `s`, so `s.particle['CA']` is `s['CA']`. Both spellings remain: removing the longer one would be a special case in a rule that has none.
- On an array of sets, `xs.residue(...)` is allowed only with a subscript after it (`xs.residue('HIS')[0]`: one per set). Without one the result would be an array of arrays of sets of differing lengths, which VIAL has no type for, E0319.
- `scope=` together with a dot is E0202: the scope would be given twice.

## Publishing

Every top-level name is an output unless it starts with `_`. A value whose length changes per frame cannot be a series, and used to be an error (E0401) that the user silenced by listing what to publish in `__all__`. It is now simply not published, with W0401 saying so, because the value is usually an intermediate and the error fired on correct scripts. Selections are published whatever their length, since a representation can use a set that changes. `__all__` is gone (E0803 says what replaced it); the underscore does its job.

## Silent mistakes are diagnosed

Things that used to compile and compute something other than what was meant:

| Written | Was | Is |
| --- | --- | --- |
| calling a value, `d(3)` | nothing, silently | E0319, naming the binding when it hides a built-in |
| `at(x, frame=0)` of a static `x` | `x` | W0409 |
| `mean(series)` with no axis | `series` | W0410, offering `axis='frame'` |
| `sin(90)` | the sine of 90 rad | the sine of 90° |
| `sin(pi / 2)` | the sine of π/2 rad | W0504, offering `(pi / 2) * 1 rad` |
| `len(s)` of one set | the particle count, as `count` | E0313, offering `count(s)` |
| a def passed to a def and called | never worked; the reference said it did | E0801 |

## Loops

A `for` statement is unrolled when compiling, so its number of turns must be known then (a range of constants, an array of static extent, a selection; at most 4096). That covers the loops that are really a way of writing several statements. It cannot cover a loop over something whose length changes per frame, or one too long to unroll.

For those, a comprehension maps, a reduction with `by=` or `axis=` reduces, and `fold(step, x, init, axis=0)` carries a state along the first dimension of an array within a frame, exactly as `fold` already carried one along the frames. The alternative was a loop evaluated at run time (the IR had an unused `FOR` op reserved for it, now removed). It would have needed names that are rebound per turn at run time, which nothing else in the evaluator has, and every case collected so far is a map, a reduction or a scan. `fold` along any axis but the first is E0316: move the axis first.

## Superposition

`md_float3x3_extract_rotation` finds the rotation with Horn's quaternion method, in double precision, where it used a single-precision SVD. The SVD lost enough on near-degenerate covariance matrices that a structure superposed on itself had an RMSD of 0.15 Å on the test peptide; it is now 2e-7. This changes `rmsd`, `fit` and `rmsf` everywhere, not only in VIAL.

## Known gaps

- The kernels' argument names are not read from the table (above).
- `unittest/test_vial_bench.c` is a benchmark in the unit test target; it belongs under `benchmark/`.
- The hand-written function tables of the reference can drift from the generated index. The examples under them are tested; their prose is not.
