# mdlib as an embedded renderer for Python: plan

Goal: a light renderer for notebooks and Python, for those who now use py3Dmol with VeloxChem. `pip install` a package, hand it a
molecule or a result, and get a view that can be turned, also after the notebook is saved. Drawn by mdlib, with orbitals and
densities evaluated on the GPU. It has to do what those users do today. It does not copy how: neither the API of py3Dmol nor its
list of features.

Status: plan. A throwaway spike (December 2026, not in the repository) checked the parts marked *measured*. In mdlib, on the branch
`claude/webgl2-shaders`: the shared shaders, what a renderer needed from viamd (surfaces, volumes, glyphs, the first view, color
maps), labels, systems from arrays, and batches without a GL context. A first version of the scene with its steps (`md_view.h`) is there
too, and is to move out of mdlib (see below). Not begun: the layer it goes to, the page and the package.

## What goes where

mdlib is the low level mechanisms that VIAMD, OpenSpace and this renderer have in common. What only this renderer needs does not go into
it, but into a layer of its own between mdlib and Python: a C library in its own repository, with mdlib as a submodule, as VIAMD has it.

| | Holds | For example |
|---|---|---|
| **mdlib** | Mechanisms, which choose nothing for the caller | Batches, surfaces, volumes, color maps, systems, kernels |
| **The layer between, C** | What makes a choice for the user, or something to be handed on | The scene and its steps, color ranges and defaults, the page and its player, contexts for images, an orbital as one call, the conventions of VeloxChem |
| **Python** | What is about objects of Python | Output in a notebook, what is taken from VeloxChem's objects |

The rule of thumb for what this work adds to mdlib: it benefits more than one of its consumers, which are VIAMD, OpenSpace and this renderer.
It is not about fixes, which go in regardless. Two additions have only this renderer as a consumer so far:
- The labels (`md_label`, `md_gl_label`), as VIAMD and OpenSpace draw text by their own means. They stay in mdlib.
- The buffers in memory (`md_gl_memory_begin`). They are inside of `md_gl`, so nothing outside of mdlib can do it.

The layer between is what Python calls: opaque handles, arrays of numbers and strings, so that no struct of mdlib has to be written down
again in Python. VIAMD could link it too, to save what it shows as a page. As it pins its mdlib, the player and the shaders it was written
for stay together.

## What it has to replace

From the source of VeloxChem (93f633027, June 2026): 14 of its files draw a molecule, with py3Dmol, and with k3d for orbitals and
densities as an alternative.

| What the user sees | Where | How it is done there |
|---|---|---|
| A molecule, sticks and small spheres, with indices, elements or own text at the atoms | `Molecule.show` | A label per atom |
| Given bonds; bonds that form and break, dashed, in colors | `Molecule.show`, `TransitionStateGuesser` | Through RDKit to an SDF text; a cylinder per bond |
| A gradient, a dipole moment: arrows | `Molecule.show`, `RespChargesDriver` | An arrow per atom, scaled by a constant |
| Atoms colored by charge, with a scale | `RespChargesDriver` | JavaScript put into the page; the scale is a matplotlib figure |
| Points with a value: the charges of a C-PCM cavity | `CpcmDriver` | A sphere per point, or an XYZ text of helium atoms |
| A few marks: the particle and the hole, a bond's energy | `ExcitedStateAnalysisDriver`, `AtomBdeDriver` | Spheres, a cylinder, labels |
| The surroundings, thin and translucent | `show_embedding`, `show_solvation_box` | A second model |
| A vibration, back and forth | `VibrationalAnalysis.animate` | Displacements as extra columns of an XYZ text |
| The steps of an optimization, a scan, an IRC, a guess of a transition state, conformers | `OptimizationDriver`, `TransitionStateGuesser` | A slider that makes a new viewer, below a new plot of the energies |
| A trajectory | `OpenMMDynamics` | A PDB text of all frames |
| An orbital, picked from a list with energy and occupation (HOMO-1, HOMO, ...), alpha and beta, also NTOs | `OrbitalViewer` | A cube file as text, twice (each sign), in a new viewer per orbital |
| A density, picked from named ones; attachment and detachment side by side, turned together, fragments in colors | `DensityViewer`, `ValetAnalyzer` | As above |
| A framework with the names of its residues | `mofbuilder` | A label per residue |

What this says:
- **Small molecules come first**, with labels, arrows and dashed bonds. No cartoon, no molecular surface, no hovering or clicking
  is used in there. mdlib brings proteins along for free, but they are not the test.
- **More than a third of it is one thing out of many**: a step, a frame, a mode, an orbital, a density, a state. Each is built by hand, and
  with py3Dmol each change makes a new viewer, which forgets how the user had turned the molecule.
- **The rest is values**: on atoms, on points, as vectors. Each goes through text or a loop, and none has a scale of its own.
- **The data is in memory**, as arrays, not in files.

Not looked at: what users write themselves. The tutorials (eChem) also use py3Dmol directly, at least for structures and normal
modes. Worth asking a few of them before stage 1.

## Concepts

Five, which cover all of the above:

| | | Examples |
|---|---|---|
| **System** | Atoms and bonds, given or found | A molecule, a solvent, a protein |
| **Values** | Numbers or vectors on its atoms, on points or in space. They bring a unit and a scale, which is drawn with them | Charges, a gradient, a cavity, an orbital, a density |
| **Layer** | What is shown (a selection, points, a field), how, and by which values it is colored | Sticks, spheres, arrows, labels, a surface |
| **Steps** | What there is many of, and one is shown. All layers follow. The view stays as it is turned | Geometries, the phase of a vibration, orbitals, states, isovalues |
| **Panels** | Views beside each other, turned together or not | Attachment and detachment |

Steps are what makes the difference in use. py3Dmol has them for the frames of a trajectory, not for orbitals, densities or states,
where VeloxChem makes a new viewer instead. A page holds as many of them as it is told to,
and then its slider works without Python; with Python running, the others are computed when they are asked for.

What makes it light: numpy is all it needs. A slider is part of the page, not an ipywidget. Nothing is loaded from elsewhere, so a
saved page works offline. Importing it starts no GPU: that waits for the first orbital.

## Decisions

**1. In a notebook the output is a page, drawn by WebGL2 with mdlib's own shaders.**
The first version of this plan ruled WebGL out, as the shaders read everything through buffer textures. That was wrong: they
become 2D textures by a define, and a batch (`md_gl_batch_t`) is already plain data. The page holds the batches, their buffers,
the shaders and a small player. It loads nothing from elsewhere and needs no Python once it is made. The shaders are one set of
files for both (see below), not a translation.

**2. Compute stays in Python, on a headless md_gpu. The page gets the mesh.**
md_gpu needs no window, surface or GL context. An orbital is a mesh of `MD_GL_TRIANGLES` once it is extracted, and turning it
costs the kernels nothing. What this gives up: a page without Python shows only the surfaces it was made with, but for orbitals, see 3.

**3. WebGPU for the surfaces of orbitals only.** The page draws by WebGL2, and needs nothing else. Where the browser has WebGPU too it computes
*new* surfaces of orbitals, without Python, see "Orbitals in the page".

**4. A flat C API, that of the layer between, called with ctypes. No binding generator.**
One wheel per platform rather than one per platform and Python version, and other languages get the same API.

**5. Images are still made natively**, by `md_gl` in an offscreen context: figures, scripts, and the reference for the page.

**6. No layer that imitates py3Dmol.** An earlier version of this plan had one (`addModel`, `setStyle`). It would tie the package to
the concepts it is meant to improve on. VeloxChem's own functions are the way over: `molecule.show()` stays what users type, and
calls this instead.

## What the spike showed

*Measured* on a GTX 1060, Windows, 800x600. The page against the image `md_gl` and `md_gl_post` make of the same scene:

| Scene | Page | PSNR | Per frame |
|---|---|---|---|
| Ciprofloxacin, ball and stick | 80 kB | 53 dB | 0.5 ms |
| 1A64, 1 500 atoms, cartoon | 142 kB | 56 dB | 0.9 ms |
| Nucleosome, 25 000 atoms, cartoon and bases | 445 kB | 55 dB | 0.9 ms |
| 1K4R, 9 000 atoms, space fill | 184 kB | 42 dB | 1.0 ms |
| 5-helicene, HOMO, 66 000 triangles | 882 kB | 56 dB | 1.2 ms |
| 5-helicene, density, 58 000 triangles | 800 kB | 55 dB | 1.2 ms |

- Every variant of the shaders compiles and draws in WebGL2 from one shared source: 36 of `md_gl`, its 4 transform feedback
  passes and 38 of `md_gl_post`. The page used the quality ambient occlusion, the shadows, the physical shading and the FXAA.
- Translucent surfaces work in the page, by the passes of viamd: 1.4 ms per frame for the HOMO, 0.7 ms opaque.
- The splines are evaluated in the page, by the passes of mdlib. It is sent atoms, not a mesh of the cartoon.
- It ran in JupyterLab 4.3 and in a notebook exported to HTML, in a sandboxed iframe. Dragging and the wheel work. Picking gives
  atom indices, which were not checked against the desktop.
- The first picture takes 0.6 to 3.6 s, nearly all of it Direct3D compiling shaders.
- On a software renderer: right, but 220 to 280 ms per frame.

Kernels from Python, without GL: an orbital of 5-helicene (596 AOs) in 4 to 7 ms and its density (73 functions) in 46 to 49 ms,
readback included. One CPU thread takes 3.7 s and 11.4 s. The first time ever on a machine, the density kernels compile for 5 s.

Not tried: Firefox, Safari, phones, Colab, VS Code, GitHub, pages on Linux, macOS, copies (assemblies),
an orthographic view. Why space fill is further from the desktop than the rest (2% of its pixels differ visibly) is not known.

## One set of shaders for GL 4.1 and WebGL2

*Done* on the branch `claude/webgl2-shaders`. The same files, each behind a prelude that the host puts in front:
`src/shaders/prelude_gl41.glsl`, which has the rules they keep to, or `src/shaders/prelude_webgl2.glsl`. *Measured* against the original,
on the desktop at 1600x1200:

- **Same image.** 0 pixels differ in six scenes, nor in three with the TAA over 24 frames, with motion blur and without.
- **Same speed.** GPU times of the draw and of the post processing agree within their spread from run to run (a few percent, in
  either direction). Only on this one NVIDIA card: AMD, Intel and Apple's OpenGL are to be checked before it is merged.
- **Same pages.** Those made from the shared files are as close to the desktop as those from translated ones.

| In the files, once | Why |
|---|---|
| `BUFFER`, `UBUFFER`, `FETCH(b, i)` for `samplerBuffer`, `usamplerBuffer`, `texelFetch(b, i)` | The desktop's prelude defines them as just that, the page's as a 2D texture |
| Plain varyings (`vf_*`) for the `VS_FS` blocks, `flat` on integer outputs | ES 3.00 has no blocks between stages |
| No initial values of uniforms: the host sets them | Not in ES. Only `u_tc_scl` was not set already |
| Literals and conversions written as floats (`compose`, `taa`, `velocity_tile_max`) | ES converts nothing by itself |
| `polygon_load` fills local arrays and copies them into the struct | Direct3D writes no array in a struct by a variable index |
| `#extension` in the prelude | ES wants it before anything else |

About 390 lines in 28 files, nearly all renames. What ES lacks (`packUnorm4x8`, `bitCount`, `findMSB`, `bitfieldReverse`,
`textureGather`) is written out in the page's prelude, so the desktop keeps its own. `gbuffer.glsl`, which viamd puts in its
shaders, does not change.

What it costs is discipline. Shared files stay within ES 3.00: no geometry or tessellation stage, no `gl_PrimitiveID`, no images
or storage buffers, or they have a variant without (the surfaces). A uniform that is not set is 0 without a word. And drivers for
the desktop accept what ES refuses, so a test has to compile and draw all of them in WebGL2, or the first careless `1` for `1.0`
breaks the page.

That test does not have to use a GPU: all 156 stages of the 78 programs go through `glslangValidator` (Vulkan SDK) in 2 seconds. It
does not say what a browser's Direct3D makes of them, which took all of them when last tried, before the files were tidied.

The post processing (`md_gl_post`) is among these. Its C code uses nothing WebGL2 does not have but for two formats: `RG16` needs
`EXT_texture_norm16` or becomes `RG16F`, and `R32F` is not filtered without `OES_texture_float_linear`. In a page the opaque passes
(occlusion, shadow, compose, display, FXAA) have been compared with the desktop. The depth of field, TAA, motion blur and marks have only
been compiled and drawn one by one.

## Ray tracing

viamd's ray tracing (`raytrace.frag`, `raytrace_filter.frag`) is fragment shaders alone, and could follow the same way. *Checked* without
a GPU, never run in a browser:

- **It is ES 3.00 but for its buffers.** With 4 declarations and 26 reads changed to `BUFFER` and `FETCH`, `glslangValidator` takes all
  of the 32 variants tried of the tracing and those of the filter.
- **Direct3D's compiler is slow on it.** `fxc`, by way of SPIRV-Cross and so only about what a browser does: 5 s for the plain scene, 12 s
  with copies, 16 to 21 s with translucent surfaces, and more than 50 s for the light of the translucent themselves (`LAYERS`), where it
  was stopped. The filter takes less than a second. A page would build it in the background (`KHR_parallel_shader_compile`), begin
  without it, and leave `LAYERS` out until it is made smaller.
- **Targets.** The sums are blended into `RGBA32F`: `EXT_color_buffer_float` and `EXT_float_blend`. The normals of the coarse
  grid are `RG16`, as above.
- **The hierarchy** is built on the CPU with threads (`md_gl_rt_scene`). A page gets it made, or builds it in a worker if the atoms move.
- **A pass that takes too long** makes the browser drop the context, or the system reset the driver. Tiles and few samples a frame, which
  viamd has already, are then not an option but a must.

After the translucent surfaces, and optional: a page looks right without it.

*Done*, with one tracer for VIAMD, the page and `png()`: `md_gl_rt` and `rt_trace.frag`. It has one loop for all rays of a sample instead of a function that
is copied to where it is called from, which `fxc` takes 4 s for with all layers of translucent surfaces, against more than 50 s before. What a
program never uses is left out by defines at the top of the shader. The filter is one as well, `rt_filter.frag`: in the page 64 samples of an orbital are
with it as near to 2048 as 256 were without, and the one of the first moment is lit as it will be. It took 0.9 s more to compile, and nothing in the
shader but a `?:` of two structures, which WebGL does not have.
What came up on the way, and is of use to whoever draws with these shaders in a browser:

- **`GL_TEXTURE_BASE_LEVEL` is not to be trusted there.** With the levels of the linear depth made as `md_gl_post.c` does it, the source being the
  base level, Chrome reads others by way of Direct3D, and the occlusion and the shadows are wrong where they look further than some pixels. With
  the level in `u_src_lod` and `GL_TEXTURE_MAX_LEVEL` alone it is right.
- **A program with several outputs is compiled twice**, the second time when it is first drawn with, for which the browser stands still.
- **The jitter matters as much as the filter**: the frames of a view that stands still have to see the pixels at other places in them.
  `visibility_temporal.frag` takes care of the occlusion then, as in viamd.

**What could make the noise less**, measured on the HOMO of 5-helicene in the page, against 1024 samples. With the
filter it is off by 2.8, 1.65, 0.84 and 0.54 % of the radiance after 1, 4, 16 and 64 samples, without it by 11.8, 6.5, 2.35 and 0.96. Others were tried in
NumPy, where the one there is comes to 2.8, 1.6, 0.77 and 0.49, as it is without the limit that the shader has beside a nearer surface:

- *The places in the pixels.* At the outlines most of what is off after 4 samples is not noise: without rays 4 frames are 8.4 of 255 off there, and with
  them 10.4, from one frame for each sample. More frames than samples, which are cheap, are seen the most, and no filter can do it. *Done* in the page.
- *Samples that are even among neighbours.* The sequence of a pixel starts at random. From a lattice over the pixels (R2) it is 14 % less after 1 and after 4
  samples, 24 % inside of the surfaces, and the same from 16 on. By the order of Morton it is less than that. It costs nothing. *Done* (`first_start`).
- *A second pass* of a small radius: 18 and 10 % less after 1 and 4 samples, and more from 16 on, so only while there are few. With the lattice 31 and 23 %.
  *Done* for up to 8 samples that are all of this view (`few_samples`), where a guide for it was found to change little.
- *The place on the surface* as a feature beside the normal: 6 and 3 % more after 1 and 4 samples, 2 and 4 % less after 16 and 64. Hardly worth it.
- *A network* (Open Image Denoise) has weights of 0.6 to 7.7 MB, and needs compute shaders or each of its layers as passes.

With the three that are done the finished picture in the page is off by this much, of 255, against 2048 samples. At the outlines, and inside of them:

| Samples | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| before | 13.5, 5.7 | 12.1, 4.6 | 10.4, 3.5 | 7.9, 2.5 | 4.9, 1.9 |
| now | 7.9, 3.7 | 6.7, 3.2 | 5.6, 2.7 | 3.9, 2.2 | 3.2, 1.8 |

The pass that gives the light of a coarse grid to all pixels (`PASS_ENLARGE`) had a loop that Direct3D never left, as browsers translate it. VIAMD
draws with OpenGL and was never touched by that, and no page drew with it. None of the loops of the filter is like that any more.

## Translucent surfaces

*Done* on the same branch: `md_gl_surface.h` draws them, with the shaders in `src/shaders/surface/`. It is the method viamd had
(two peeled layers, what is behind them stochastic, averaged over frames), and viamd now draws with it: its own copy
(`isomesh_utils.cpp`, `isolines.h` and five shaders) is gone. What is lit and how the isolines are painted is one file,
`surface_shade.glsl`, which the raycaster of volumes (`md_gl_volume.h`) includes too.

*Measured* against the code it replaces, both with the same floating point options: 154 files of raw pixels from 17 scenes, and the
G-buffer of four opaque ones, are the same byte for byte. They have one to 140 frames, media, color volumes, fields with
isolines, an orthographic view, the eye inside, a jittered camera and one that moves. And viamd itself, on 5-helicene with orbitals,
a field with isolines, opaque and raycast surfaces: 15 images, which differ from the old ones as those do from run to run (dither,
and noise of the translucent ones).

Where they go is where `md_gl_post` takes them already (`md_gl_post_input_t.radiance`). The variant without tessellation keeps to
ES 3.00, with the number of the triangle from the vertex shader for `gl_PrimitiveID`, and the pages of pymdlib draw with it. Their
triangles are curved as the native ones are, without a tessellation stage: a vertex shader (`surface_patch.vert`) makes the same patches
(`surface_patch.glsl`) from instances of a grid, and an edge has the same pieces from both of its triangles. In the spike the method ran in WebGL2 with shaders of its own. The absorption inside of a
surface also needs `OES_draw_buffers_indexed` and `EXT_float_blend`; without them that part is left out. It adds about 120 kB to a
page.

## The van der Waals surface

It is not made into triangles. It is the union of the spheres of the atoms, and stays that: `md_sphere_union.h` finds what each sphere has
inside of the others, as caps, and the renderer casts rays at the spheres without them (`md_gl_surface.h`).

Spheres as atoms and this surface can have the same geometry, and look the same when opaque with the colors of the atoms. The
difference is what the color and the opacity belong to:

| | Spheres of atoms | The surface |
|---|---|---|
| Is | An object for each atom | One surface around all of them |
| Color | Of each atom | Uniform, of the atoms, or of values on the surface, with isolines |
| Seen through | Not drawn so: each would show inside of the others | One opacity. Nothing of the spheres shows inside of it, only its front and back |
| Among other surfaces | | In one composite with the isosurfaces, in the right order: an orbital inside of it |

The values are given at points, such as the tesserae of a cavity with their areas (`md_point_field.h`; without areas each point counts
the same), or as a field (a volume). With the
radius of a solvent added to those of the atoms it is the solvent accessible surface.

Compared: opaque, each pixel with a ray cast on the CPU against all of the spheres. Seen through, with a fine mesh of the same shape
drawn as the isosurfaces are: the same but at the seams, where the mesh rounds its normals.

## Labels

mdlib has labels, and not text: a short string at a point of the scene, with a size, colors, a halo and a box behind it. It has no ImGui
and loads no fonts. Two parts, so that who draws text on their own takes only the first:

- **Where they are** (`md_label.h`), without a graphics API: the size of a text, the box of each label in pixels for a camera, and
  whether something is in front of its point. A label is hidden as a whole.
- **Drawing them** (`md_gl_label.h`), over the finished image: one texture of a font, one program, for OpenGL 4.1 and WebGL2.

**Overlaps are up to the caller.** mdlib moves nothing. It gives the boxes and takes an offset for each label.

**The font** is DejaVu Sans, 313 characters: ASCII, Latin-1, Greek, super- and subscripts, some signs and arrows. Other ones are an
empty box. It is baked by `tools/gen_label_font.py` as distances to the outlines of the characters, 293 kB, sharp at any size. A saved page
would take the characters it uses. There is no kerning, and no script written from the right or joined.

**The page would draw them the same way**, with the same shaders, and not as text of the page: they then are where they are in an image,
and move with the picture. Titles, legends and controls remain text of the page.

*Checked* on the CPU: strings against the exact coverage by the outlines of the font, off by 0.013 to 0.025 of a pixel's color and not
shifted. The program compiles and links behind both preludes. Not yet compared as drawn by a GPU.

viamd still draws its labels with ImGui. It could take the hiding from here.

## How electronic structure gets to the page

| | Python running | Saved page |
|---|---|---|
| Turn, zoom, pick | In the page | In the page |
| Another orbital, density or isovalue, with WebGPU | In the page, as a mesh: 13 to 72 ms, a density up to 0.2 s | The same |
| Without WebGPU | Kernel, then the new mesh: 4 to 50 ms and up to 0.8 MB | Only those stored in it |

So one player, fed in two ways: from the page itself, or by messages from Python (an anywidget).

**Orbitals and densities in the page.** For pages that are kept, and for a kernel on another computer, which the page can not ask. It ends in a mesh, not in
rays through a volume: the ray tracing, translucent layers and coloring by a field all need triangles. The kernels that there are do it, by
WebGPU. *Done*, in Chrome:

- The 19 kernels that an orbital goes through on its way to a mesh are compiled to WGSL by Slang when pymdlib is built, from the one source. They
  are 34 kB with gzip and take 0.8 s to compile, the first time.
- The meshes are as those of Vulkan: for orbitals of 105, 229 and 552 functions, at a tenth of the isovalue to ten times as much, all vertices are
  within 0.002 bohr of the surface, which is closed, and has the same number of parts and the same area.
- Any isovalue of an orbital takes 13 to 72 ms on a GTX 1060, with the mesh read back for WebGL2.
- Densities share 15 of the kernels and have 4 of their own, which are 49 kB together and take 2 s to compile. They go by the matrix (the D form),
  whatever they are of, and not by the squares of their functions, which are more kernels for what is faster only when there are few of them. The
  meshes are held against the same: 17 to 75 ms for 105 and 229 functions, 0.1 to 0.2 s for 552.

**What it takes in the kernels.** One source is enough for all: compiled for Vulkan they are the same as before, to the byte but for the order of two
stores. What differs is behind words of `md_gpu.slang`, which has them in its section "WebGPU".
- *Addresses.* WGSL has none. One becomes an offset into a large buffer, by a type in `md_gpu.slang` that is a plain pointer elsewhere (`MdPtr<T>`).
- *Atomics.* What is counted on is in a second buffer, as one can not be bound as both, and those of a group are declared `Atomic<T>`.
- *Barriers* may only be where all threads of a group provably get to. Where something decides about one the first thread says it for all
  (`MD_SAME`, by `workgroupUniformLoad`).
- *Subgroups* are not needed, and Firefox and Safari do not have them: with each thread as one of its own the mesh is the same, as fast.
- *Groups of 256* at most is what every device has. Two kernels have 512 elsewhere, which is one number in them.
- *Memory of a group* is 16 kB in any browser, and a density's kernels take 32. Most devices have it, and a page asks for it.
- *Loops* are not unrolled for a browser where that made the kernels of a density compile for 25 s instead of 2. The surface of the density of
  5-helicene takes 0.16 s that way, and took 0.4 before.
- *Tables of addresses* hold offsets there: 4 bytes each, and not 8 (`MD_ADDRESS`).

**What it takes in the page.** For one orbital the part of the host is small: three times it reads a few numbers back, which say how large the next
buffers are. It is a file of JavaScript in pymdlib (`isosurface.js`), so neither a WebGPU backend of md_gpu nor mdlib as WebAssembly is needed for it. The
page gets what `md_gto_iso` makes of the basis once (`md_gto_iso_gpu_basis_create`), of an orbital its coefficients, 0.2 to 1 kB for molecules of 105 to 552
functions, instead of a mesh of 0.1 to 0.8 MB, and of a density the tiles of its matrix (`md_gto_dmat_t`). Its player gets a mesh as before.

**Densities of proteins, by tiles.** *Done.* The eigenvectors that a density was made into take the cube of the number of functions: 0.7 s
for 2000, 13 s for 5000 and 100 s for 10 000, on eight threads. mdlib does without them: `md_gto_dmat_t` keeps the 16 x 16 tiles of the matrix whose
functions meet, `md_gto_dmat_add_sph_rows` makes them from the matrix a block of rows at a time, and `md_gto_iso_field_create_dmat` finds surfaces from
those, on the GPU, in the page, and on the CPU where there is no other way. For the SCF density of a protein of 1152 atoms and 9072 functions
(`protein.h5`, DEF2-SV(P)) on a GTX 1060:
- 19 % of the tiles are kept, 35 MB as floats and 15 MB by blocks, and the page with them and the mesh is made in 2.8 s, where it took 107 without them.
- The browser finds the surface at 0.01, 2.04 million triangles, in 3.8 s the first time, in which it compiles the kernels, and then any other in 1.3 to
  1.9 s. At its vertices the density is right by its definition, to within 0.002 bohr.
- What the matrix has is summed without functions below 1e-6. That moved no surface of 5-helicene by more than 1e-4 bohr, a two thousandth of a cell.
- Densities of few functions got larger, and slower without a GPU. What an excitation moves is two functions, some kilobytes of a page, and its tiles are
  those of any density of the molecule: 15 kB for 105 functions, 57 for 229 and 385 for 552, where its mesh is 501, 699 and 829. On the CPU that one
  takes 2.9 s and took 0.8 before. With a GPU both take 0.1 s.

**Bits by block.** *Done* (`md_pack.h`). Tiles differ by orders of magnitude in how large their elements are. All are whole numbers of one step, and each has the
bits that its largest needs. How large that step may be is said by how far a surface moves, and not by how far the density is off: with steps
of an eighth of the least isovalue that a page can show, which would have been about 8 MB for the protein, surfaces there were up to 0.025 bohr from where
they belong. So it is a 256th of it, with which they are as good as from floats:

| | SCF density | as floats | HOMO | as floats |
|---|---|---|---|---|
| amide, 105 functions | 17 kB | 29 | 0.2 kB | 0.4 |
| mol, 229 | 69 kB | 123 | 0.4 kB | 0.9 |
| 5-helicene, 552 | 450 kB | 749 | 1.1 kB | 2.2 |
| protein, 9072 | 15 MB | 35 | 3.0 kB | 36 |

Fewer bits for tiles whose functions hardly overlap, with a step that goes by how much a tile can add to the density, brought nothing at the same error.
A step four times as small is 12 % more.

The coefficients of orbitals are in blocks along one orbital, as each is used by itself, and of 16. Of the protein, for six orbitals from the lowest to above
the gap on average, where one is 36 kB as floats:

| Step | Largest error where the orbital is near 0.05 | Blocks of 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|
| 2e-4 | 1.8e-4 | 3.1 kB | 3.1 kB | 3.4 kB | 3.9 kB |
| 2e-5 | 1.6e-5 | 5.0 kB | 5.2 kB | 5.7 kB | 6.5 kB |
| 2e-6 | 1.4e-6 | 7.6 kB | 7.9 kB | 8.6 kB | 9.6 kB |

That is in VeloxChem's order of the functions, which has those of a kind together. Atom by atom, or with the atoms along a curve through space, as tiles
have them, blocks of 16 take 6 to 13 % more: large and small coefficients are then neighbours. So orbitals stay as they come.

**Tiles from the file.** *Done* (`md_gto_dmat_pack`, `md_gto_dmat_unpack`). When pymdlib reads a matrix of a file the first time it goes into tiles at once, a
block of rows at a time and never in memory as a whole, and they are stored in the file where it can be written to, and beside it where not. For the
protein that is 20 MB, in steps of 2^-24, in place of 660 for each spin. The first reading takes 2.5 s with the file in the system's memory, and each later one 0.07. What is
stored says for which basis and atoms it is, and is checked when it is read, as what is in a file may be anything.

They are in the group `mdlib` of the results, or in `<results>.mdlib` beside them, each with a mark of 16 rows of the matrices it is of
(`md_vlx.c` has the names and the mark). mdlib's reader of VeloxChem files publishes them as `orbital/{total,difference}/density/tiles`, and
`md_qm_density_dmat_read` gives them for a basis and positions, unless the orbitals are newer. *So VIAMD takes them too*, which makes its tiles from the
orbitals otherwise, in a second for the protein on 8 threads: read they are there in 62 ms. At 60000 points around that protein the two are 1e-8 apart
where the density is below 0.1, 3e-6 near the nuclei, and ELF 1e-6, which the cutoff alone changes by 1e-4. VIAMD writes none.

**Orbitals of a file** are read only as far as a page has them, 468 of the protein's 9072 in half a second and 50 MB of memory, and kept in blocks of 16 in
the same steps and the same group: 9 MB (`pymd_pack`). Only pymdlib uses these. VIAMD reads the orbitals it shows from the file already.

Also open: the tiles kept on the GPU between two questions of a page to Python, larger cells for proteins (0.4 bohr is a quarter of the triangles, which are
curved where they are drawn), and diffuse functions, which meet more of each other.

**Where it works.** Only in secure pages: a file, `localhost` and https, also in the sandboxed frame of a notebook. Not in a notebook of another
computer by http. There, and in a browser without WebGPU, a page shows the meshes that are stored in it, as now.

*Not tried:* Firefox, Safari, phones and GPUs of others than NVIDIA. For the Intel HD 530 Chrome has no WebGPU.

The other two ways would work in every browser, and are for when that is asked for: values by a fragment shader of WebGL2 and triangles by
JavaScript, which is a second way to a mesh to write and to hold against the first, and mdlib as WebAssembly, by one thread, where the HOMO of
5-helicene takes 0.6 s on all of them natively.

## What is missing

**Moved from viamd**, which now uses them from here. Each was compared with what it was, the drawing on the GPU.

| What | Now in |
|---|---|
| The first view, and to fit a view to the atoms | `md_camera.h` |
| Color maps, ranges and scales, what values span | `md_colormap.h` |
| Volumes: through a transfer function, cut by planes, on slices, isosurfaces by ray casting, colors of atoms in a volume, histograms | `md_gl_volume.h`, `md_transfer_function.h` |
| Points with values, as glyphs with sizes and colors of their own | `md_gl_glyph.h`, over the shapes of `md_gl_list.h` |
| Translucent surfaces, meshes and the van der Waals surface | `md_gl_surface.h`, `md_sphere_union.h`, `md_point_field.h` |

**In viamd, to be moved.**

| Needed for | Where | What holds it there |
|---|---|---|
| From a system to the mesh of an orbital or density | `iso_meshes.cpp` (1 400 lines), `density_cache.cpp` | The application's state and its task system. What they call is in mdlib (`md_gto_iso_gpu_extract`): a plain call that waits is new and short, and viamd keeps its jobs |
| Names of fields (`es/orbital`, `es/density`) | `field.cpp` | ImGui, for the picker only |
| Later: the ESP and others on a surface | `surface_field.cpp` (2 500 lines) | The task system, textures. VeloxChem draws none of these today, viamd does |

**In viamd, could be moved.** For images of the best quality, not for what py3Dmol does.

| What | Where | |
|---|---|---|
| Depth of field as the mean over a lens | `gfx/lens_mean.cpp` (130 lines) | Its own code, without the application's state |

It stays in viamd: the handles that planes are moved with, plots (`density_map.cpp` among them), legends, all controls.

**Nowhere yet.**

| Gap | Now |
|---|---|
| Shaders for the page | The shared files behind the prelude, written out by the build |
| The page | Written from the record of `md_view.h` (`md_view_internal.h`): its buffers, batches and scales |
| The player | New, JavaScript (160 lines in the spike). Of `md_gl.c` it needs the frame uniforms, the draws, and in time the levels of detail |
| Orbitals from arrays | `md_qm_publish_basis` and `_atoms` take a basis and atoms. VeloxChem orders its functions differently: `md_vlx.c` has the table for it, for files only |
| Where the basis sets are | `md_vlx.c` looks beside the executable, which is then `python.exe` |
| An offscreen GL context, for images | WGL and EGL are in pymdlib (`pymd_gl.c`); CGL to do |
| A fixed CPU baseline | `FindAVX.cmake` probes the build machine: a wheel could crash on an older CPU |
| Generated shaders | *Done*: in the build folder, where two builds from one checkout do not collide |
| Tests that draw | `test_gl_*.c` make batches without a context. The comparisons made for the shaders, surfaces and volumes are not in the repository |
| The solvent excluded surface | py3Dmol has it, VeloxChem does not ask for it. *Done*: `md_ses.h` finds its parts, `md_gl` draws them in batches, and `md_gl_surface` as a surface that light passes, by its spheres, probes and saddles. The ray tracer has the same spheres, and the saddles as triangles. In the page and its images it is a style of a surface. Of what is drawn by batches the ray tracer is without the saddles and the probes still |

There already: sticks that are dashed, double or colored, orders of bonds, arrows (`md_gl_list_arrow`), selections, cartoons, spheres and
sticks by the thousands, normal modes and steps of an optimization as read by `md_vlx.c`.

**A system from arrays.** *Done* on the same branch: `md_topology_system_init` takes the elements or the names of the atoms, and if
there are any their bonds, residues, chains, masses and charges, all as arrays (`md_topology_build.h`). It is the description the PSF
and prmtop loaders fill, which asks for less than it did. It holds no positions: those are a state's, which may point at the caller's
array, and further steps are further states. Bonds are all there are, some of them, or none given and then found by distance. A pair
given from both sides is one bond, and an index of no atom is refused. Masses which were moved to the hydrogens for a longer time step,
as CHARMM-GUI does, still tell the elements, and an atom of no mass is a virtual site. For the package to do: Angstrom and packed
floats (VeloxChem has doubles, those of an optimization in Bohr), and the elements as integers (`get_element_ids` gives doubles).

**Batches without a GL context.** *Done* on the same branch, and stays in mdlib: between `md_gl_memory_begin` and `_end` the buffers of
`md_gl` are kept in memory, and can be read.

**The scene.** A first version, in memory: nothing draws it yet. It fails the test above, so it moves to the layer between, with an
interface for Python instead of one of mdlib's types. It was also written before anything uses it: the smallest page comes first, and a
few cases of VeloxChem on it (a reaction path, charges, an orbital) are to show what the scene should be. `md_view.h` holds what is
shown, in slots that are numbered by the caller, and is filled by three functions:

| | |
|---|---|
| `md_view_set_points` | Where things are: the atoms of a system in a state, or positions alone (a cavity) |
| `md_view_set_layer` | What is shown on them, and by what it is colored: atoms and their bonds, bonds that are given, glyphs, labels, the van der Waals surface. Or a mesh, on no points |
| `md_view_add_step` | Keeps the scene as it is now, with a label and a value |

So anything can change from one step to the next, bonds and the number of atoms too. A step is the batches of `md_gl` with their buffers in
memory (`md_gl_memory_begin`), made by the same code as those that viamd draws, without a GL context. Buffers with the same content are
stored once: a step in which only the atoms move adds their positions. All that is given is copied, so nothing of the caller's has to
stay. Values are kept as numbers and get their colors when the last step is known, as a scale has one range over all steps, and layers
with the same title share it. What does not fit is refused with a message, and the scene is as before.

*Checked* on the CPU by its tests: what is stored against what was given. Not yet against an image: that comes with the page.

## What the three have in common

Read on 2026-12-31 in VIAMD, OpenSpace's molecule module (`feature/update-mdlib`) and pymdlib, once pymdlib had what it needs: what two or three of
them each had their own code for, and which would do as one function of mdlib.

**Small, and copies of each other: moved.** Functions without a state of their own, each with a test. VIAMD and pymdlib use them, OpenSpace is as it was:

| What | In mdlib | What OpenSpace has in its place |
|---|---|---|
| The longest bond that is drawn | `md_gl_max_bond_length` (`md_gl_mol.h`) | `glRep` (`representation.cpp`). In a cell that is periodic along two axes only it takes the size 0 of the third for its width, and leaves out all bonds above 3 Å, such as those of coarse grained beads. VIAMD did too |
| The weights of the secondary structure of one, two or four frames: single coils filled in, changes of one frame left out, the blend | `md_gl_secondary_structure_weights` (`md_gl_mol.h`) | `animatedmolecule.cpp`, with the jumps that VIAMD had: a coil is filled after the blend, and a change of one frame is told from neighbors that were changed already |
| A state between frames: positions and cell | `md_system_state_interpolate` (`md_system_state.h`) | `AnimatedMolecule::setFrame`, linear |
| The basis sets of VeloxChem: the file, the norms, the order of the functions | `md_vlx_basis.h`, without HDF5 | It draws no orbitals |
| A topology with the coordinates of another file | `md_io_state_init_from_file` (`md_io.h`) | A psf or a prmtop is opened without a look at `MD_IO_FLAG_NEEDS_COORDINATES`, and then has none |

*Since then* `md_gl_mol` works out the longest bond itself, and takes the secondary structure of the frames (`md_gl_mol_set_secondary_structure`), so
neither VIAMD nor OpenSpace has code for the first two.

**Surfaces of orbitals and densities: moved.** `md_gto_iso_surfaces_extract` (`md_gto_iso.h`) gives several isovalues of several fields as one mesh on the
host, on the CPU or with a stream on the GPU, with the settings of a mesh that is looked at. pymdlib calls it, and has the edges split now as VIAMD
had: 1 to 4% more vertices for an orbital of 5-helicene, a third more for one of an inner shell. VIAMD calls it on its threads, for one surface at a
time from the caches it keeps, and uses the two functions it is made of around its own jobs on the GPU. The GPU evens the triangles out before it puts
them on the surface and the CPU after, so the two are not the same vertex by vertex, and were not before.

**Threads stay with the programs.** mdlib takes an `md_executor_t` and has nothing behind it, as before. VIAMD gives it its task system, pymdlib one pool for
the process, for everything that takes one. OpenSpace gives none to `md_system_infer`, so it finds bonds on one thread.

**Larger, and worth it after those:**

- **Whole molecules in the cell.** *Done*: `md_system_pbc`, which puts each where its center is in the cell, as OpenSpace did. VIAMD still unwraps
  them from their first atom.
- **Ray tracing.** *Done*: `md_gl_rt_scene` (what rays meet, on the CPU) and `md_gl_rt` (the light). VIAMD keeps when to trace and how much, its settings, and
  what it does while a view moves. OpenSpace could have it.

**Better where they are:**

- Keeping frames and reading them ahead: VIAMD waits for its pool, OpenSpace reads in the background with its own. That is how a program is
  scheduled, and what they read with (`md_system_extract_t`) is shared.
- The look, scenes and steps, the camera under the mouse, the wording of labels, what a page asks Python for.
- The mesh of a grid (`pymd_grid.c`): only pymdlib draws one, VIAMD draws grids from their texture.

**What is written twice and cannot be moved so:** `player.js` (2 360 lines) does in JavaScript what `md_gl.c`, `md_gl_post.c`,
`md_gl_surface.c`, `md_gl_rt.c` and `md_gl_rt_scene.c` do in C about the same shaders. Two faults of it were of that kind: the jitter and the levels of
the depths. Of the ray tracing VIAMD, the images and the page now have the tracer, the filter and the rule for when to filter in common. What only
`md_gl_rt.c` has is the light that is carried from view to view, so that there is some while it turns: in the page it is that of the screen until the
view rests. Writing that a second time is the larger part of what is left, and only mdlib itself in the page, as WebAssembly, would end it. It needs
Emscripten and makes every page larger, so it is a question for later.

## Shape

```
Python package      view() and what is on it, notebook output, what it takes from VeloxChem and others
layer between (new) flat C API: systems, layers, steps, panels, camera -> page or image. Its own repository, mdlib as a submodule
  player (new)      JavaScript + the shaders of mdlib as GLSL ES 300. Layers, steps, panels, labels, scales
mdlib               md_gl_mol, md_gl_surface, md_gl_volume, md_gl_glyph, md_gl_label, md_gl_post, md_camera, md_colormap, md_filter,
                    md_color, md_io, md_gto_iso, md_gpu
```

A sketch, to argue about. The names are not settled:

```python
v = view(molecule)                              # a VeloxChem molecule, a file, text, or arrays
v.labels("index")                               # or "element", or own text
v.bonds(forming=[(0, 5)], breaking=[(5, 9)])
v.arrows(gradient)                              # a vector per atom, or one from a point: a dipole
v.color(charges, "coolwarm")                    # a value per atom, with its scale
v.points(grid, charges, "coolwarm")             # the same on points
v.add(solvent, "sticks", radius=0.1, fade=0.5)  # toward the background: md_gl has no translucent sticks

view(geometries, values=energies)               # steps: a slider, with the energies as its curve
view(molecule).vibrate(mode)

q = view(molecule, basis)
q.orbitals(C, energies, occupations, show="homo", keep="homo-2:lumo+2")     # steps too. keep: what a saved page holds
q.densities({"attachment": A, "detachment": D}, panels=True)

v.html("figure.html")
v.png("figure.png", width=1600, transparent=True)
```

`view("1a64.pdb")` shows a protein as one expects of it, and selections are the filter language as it is. The package does not
import VeloxChem: it takes arrays, and knows its objects by what they can be asked.

## Stages

Each ends in something VeloxChem could use, and is measured by its functions, given the arguments they get today.

**1. A molecule and its values.** The layer between, batches kept in memory, the player, the default camera and the color scales (moved),
a system from arrays, labels, arrows, dashed bonds, points with values, the van der Waals surface with values, a second system around
the first, panels. A still image shows until the shaders are compiled, and for a reader that runs no scripts. A view that is scrolled away gives up its GL context,
as browsers only allow a few at a time. A wheel from here on: without HDF5 and compute it is small.
*Done when* `Molecule.show`, `RespChargesDriver.show`, `visualize_cpcm_charges`, `show_avg_ph_position`, `show_embedding` and
`show_solvation_box` are each drawn in a few lines and nothing in them is worked around; they can be turned in JupyterLab, VS Code
and Colab and in a saved page without a network; and the page matches `md_gl` in CI at 40 dB or more.

**2. Steps.** Geometries, vibrations and trajectories, a slider and a play button in the page, a curve of values under it.
*Done when* an optimization, an IRC, a vibration and an MD trajectory play in a saved page, and the view stays as it was turned. *Done* on
2026-12-31, trajectories last: all frames of a file, thinned evenly where the page would be large. A molecule can be some
of the atoms of its file (`md_system_copy_atoms`), so that a page of a protein in water has only the protein: 601 frames in 13 MB, and not 55 in 46.

**3. Orbitals and densities.** The compute device made on first use, headless, with the CPU as fallback and a warning. From arrays or a
file: orbitals with spin, NTOs, densities, attachment and detachment. Translucent surfaces, several of them as steps, a settable
basis folder. Then Molden and TREXIO.
*Done when* `OrbitalViewer` and `DensityViewer` have nothing left to do, the 5-helicene HOMO goes from Python to a page of less than
1 MB in 50 ms once warm, and the same script finishes without Vulkan.

**4. Wheels with all of it.** Windows x64, Linux x86_64, macOS arm64. AVX2 and FMA fixed for x86, checked on import with a readable
error. HDF5 linked statically. The basis sets as package data.
*Done when* each wheel passes the tests of the stages before in a clean environment. The compute build was a 9 MB DLL.

**5. Live.** The player as an anywidget, if that is installed: steps that the page does not hold are asked of Python, and picks go back.
*Done when* any orbital of the list can be picked, and an isovalue slider follows the mouse with the kernels running in Python.

**6. Images, and more to see.** The offscreen contexts (WGL, EGL, CGL) and `png()`, which is *done* on Windows and Linux, with rays where the view is to have them, and
within 0.3 of 255 of the page in the mean. Surfaces colored by the ESP, ELF and LOL. Volumes in the
page: their shaders compile as GLSL ES 300, but have not been run there.

**Later.** md_gl on md_gpu's raster side, before Apple removes OpenGL.

## Risks

- **Direct3D.** Chrome and Edge on Windows translate WebGL to it. A program can link and still fail at its first draw, which loses
  the context: the polygons did. The tests have to draw with every program, on Windows. WebGL also refuses a draw when a sampler
  the shader never reads has a texture of another type bound.
- **Time to the first picture**, up to 3.6 s. The still image hides it. Fewer passes and compiling in parallel shorten it.
- **Readers without a GPU** get 4 frames a second. Fewer samples while turning, all of them at rest.
- **Size of the notebook.** Each view carries its shaders (40 to 90 kB) and its surfaces (up to 0.8 MB each): five orbitals kept as steps
  are 4 MB. Coarser cells first.
- **Servers without a display.** Now a matter of compute and `png()` only. Images are drawn there by Mesa, on the processor if there is
  no GPU. The kernels run there too, by Vulkan on the processor (lavapipe): an orbital and densities came out as exact as on a GPU.
- **Two copies of the draw code**, C and JavaScript. The shaders are shared, and the comparison in CI holds the rest together.
- **Kernel compile times** of seconds, the first time on each machine. Say so while it happens; consider a pipeline cache.

## Open

- The names of the package and of the layer between.
- Whether VeloxChem would call it in `show()`, and keep py3Dmol for where it is not installed. That is for its developers to say, and
  best asked before stage 1.
