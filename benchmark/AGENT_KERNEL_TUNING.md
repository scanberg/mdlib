# Tuning md_render's kernels on the M4: instructions for a local agent

You are a coding agent on Robin's M4 Mac. Your job: make md_render's raster cheaper on the GPU without changing the
image. You work in small steps, each one built, checked for correctness and measured before the next. Sphere
rasterisation, in software (compute) and in hardware (impostor quads), will always dominate the frame: it is the
main target. The pipeline around it (the passes, their order, what they read and write) is in scope too.

Read this whole file before you start. Then read the code it points to; the code is the reference, not this file
or the comments in the code (comments go stale: check what the code does).

## Rules (Robin's, standing)

- Never touch Robin's working copies (~/git/viamd and its ext/mdlib): no checkout, no edits, no builds there, no
  git commands there. Work in your own worktree (below).
- Commit as Robin, with a co-author trailer at the end of each message:
  `git -c user.name="Robin Skånberg" -c user.email="<Robin's address, from his git config>" commit`, the
  message ending in `Co-Authored-By: Claude <noreply@anthropic.com>`. Push only to your own branch. Never
  force-push and never rewrite history that has been pushed.
- One change per commit, the measurement that justified it in the message (revision, before/after).
- Talk to Robin before any major change: a new pass, a changed data layout between passes, a changed API, removing
  a feature. Small kernel-local changes you may just do, measure and report.
- mdlib's C code uses mdlib's own primitives (md_array, md_memset/md_memcpy from md_common.h, md_log, md_os), not
  libc or platform calls. Keep designs as simple as the problem allows; no patterns for their own sake.
- Benchmarks live in bench_ targets (mdlib/benchmark), never in unit tests.
- Every measurement carries a revision string (viamd's CSV prints it: viamd <hash>[-dirty], mdlib <hash>). Never
  compare numbers whose revision lines you have not checked.

## Setup

Your own worktree of viamd, with mdlib inside it, on your own branch:

```sh
cd ~/git/viamd
git worktree add ~/git/viamd-tune -b tune/<topic> origin/claude/md-render   # or the branch Robin names
cd ~/git/viamd-tune
git submodule update --init ext/mdlib
cd ext/mdlib && git checkout -b tune/<topic> && cd ../..
cmake -S . -B build-tune -G Ninja -DCMAKE_BUILD_TYPE=Release     # the options of Robin's own build: ask him
ninja -C build-tune viamd
```

(If `git worktree add` is not what Robin wants on his machine, ask; a fresh clone in a folder of your own works
too.) mdlib's own tests and benchmarks build from ext/mdlib with their own build folder:

```sh
cmake -S ext/mdlib -B ext/mdlib/build-tune -G Ninja -DCMAKE_BUILD_TYPE=Release -DMD_ENABLE_GPU=ON   # check the option names in ext/mdlib/CMakeLists.txt
ninja -C ext/mdlib/build-tune md_unittest md_render_bench
```

Shader entry points are listed in ext/mdlib/CMakeLists.txt (`ENTRIES ...` of md_render): a new kernel needs its
entry there and a re-run of cmake. Slang is compiled at build time; the generated Metal source of each entry is in
`<mdlib build>/gen/md_render_<entry>.metal`. Read it when you need to know what the Metal compiler actually gets
(struct copies, how pointers are passed, loops unrolled or not).

## Where the code is

- `ext/mdlib/src/shaders/render/md_render.slang`: every md_render kernel and raster stage.
  - Compute raster: `raster_clusters_k` (blocks of 64 spheres of clusters small on screen, `raster_clusters_spheres`),
    `raster_small` (single small elements), their pixel loop `small_pixels`, set-up `small_prepare`, tile marks
    `small_tiles`. 64-bit `atomic_max` into `vis64` (depth << 32 | name). `merge_fs` copies `vis64` into the
    hardware targets at the start of each raster pass.
  - Hardware raster: sphere impostors (`sphere_vs`/`sphere_fs` and their depth/mask twins), capsules, splines.
  - Cull: `cull_clusters` (clusters, the visible set), `cull`/`element_pass` (elements), `finalize` (indirect args).
  - Visible set: phase 1 draws what the last rasters saw, `hiz_reduce` builds a depth pyramid of it, phase 2 tests
    everything else against it.
  - Tried and dropped (mdlib 9149c540, 6f8b2595; see their commit messages):
    - Keeping only the elements that won a pixel in the visible set. Phase 1 then leaves pinholes, and one empty
      pixel makes every coarser pyramid texel above it far: on H1N1 clusters occluded fell from 82k to 255, phase 2
      drew 4.3M, the frame went 14.8 -> 18.9 ms. A sparse phase 1 is a bad occluder.
    - Phase 1's compute raster in two dispatches, the last raster's winners first and the rest behind them (so that
      most of the rest's pixels fail the depth pre-check before the hit). The same work otherwise, and slower:
      15.05 -> 16.8 ms. Visiting every block twice cost more than the hits it saved, which suggests the per-pixel hit and
      atomic are not where most of `raster_clusters_spheres`' time goes: look at its per-block and per-element work
      (set-up, `small_tiles`, the prefix sum and its barriers) before the pixel loop.
- `ext/mdlib/src/md_render.c`: the passes' order per frame (`md_render_view_draw`, `run_raster`,
  `run_raster_small`, `run_won`, `run_resolve`), list sizing, the C mirrors of the shader structs (`gpu_view_t`,
  `gpu_args_t`, `gpu_lists_t`: change both sides together; the build checks the layouts).
- `ext/mdlib/src/md_render_debug.h`: switches for measuring (no occlusion, no compute raster, the compute raster's
  size limit, probes that leave parts out for timing, the visible set's keep).
- `ext/mdlib/src/core/md_gpu_metal.m`: the Metal backend (argument binding, encoders, profiling).
- `src/md_render_bridge.cpp` and `src/main.cpp` (viamd): the bench (`--bench`) and the Profiler window's switches.

## The inner loop

1. One idea, one change. Write down what you expect it to do to which number before you build.
2. Build: `ninja -C build-tune viamd` (and `ninja -C ext/mdlib/build-tune md_unittest` for the tests).
3. Correctness gate (below). A change that alters the image is wrong unless the change is meant to.
4. Measure (below), A/B against the commit before, same session, alternating order.
5. Keep it (commit, with the numbers) or revert it. Log it either way (below).

### Correctness gate

```sh
ext/mdlib/build-tune/bin/md_unittest --filter='render.*'
```

On the M4 this runs on the real GPU. The tests compare rasters with culling and the compute raster against a
reference without them, pixel for pixel (ids and depths): `culling_and_compute_raster_change_nothing`,
`occlusion_under_jitter`, `small_clusters_whole`, `jitter_given` and the rest. All must
pass. A faster subset while iterating: `--filter='render.culling*'`, `--filter='render.occlusion*'`,
`--filter='render.small*'`; the whole suite before each commit. Never change a test's expectation to make a change
pass without telling Robin why the old expectation no longer holds.

Look at the picture too: run viamd on the dataset and compare against the previous build (screenshots at the same
camera). The probes (`--probe`) give wrong pictures on purpose; never judge the image with one set.

### Measuring

The benchmark is viamd's `--bench` on Robin's H1N1 workspace (ask him for the path and the window size he uses;
his runs are 2720 x 1344 rendered, `spinning 0.06 degrees a frame`):

```sh
build-tune/bin/viamd --bench <h1n1.via> --warmup 100 --frames 300 --spin 0.06 --gpu-times off --csv off.csv
build-tune/bin/viamd --bench <h1n1.via> --warmup 100 --frames 300 --spin 0.06 --gpu-times on  --csv on.csv
```

`build-tune/bin/viamd --bench` without a workspace prints every option. The ones that matter here:
`--small-px` (compute raster up to this size; the device default is 8 on Apple), `--lod-px` (spacefill level of
detail, default 2), `--vis-keep`, `--occlusion`, `--compute-raster`, `--probe`.

- `--gpu-times off` is the truth: the frame as a user gets it. Judge every change on it.
- `--gpu-times on` times about one GPU operation in 16 (each timed one gets an encoder of its own, after a barrier
  encoder that waits for the work before it; timing them all added 9 ms to a 14.4 ms frame) and scales the mean of
  the timed calls by the number of calls. It is the breakdown by kernel, averaged over the run. Use it to find where
  the time goes, not to judge a change. Check that the kernels' sum is near the frame's GPU time: without the
  barrier (viamd cdf2483) a timed encoder counted the untimed work still running before it, 143 ms in a 17 ms frame.
- The CSV header has the raster's counts: elements drawn in hardware and compute in phase 1 + phase 2, occluded,
  the visible set's blocks, clusters expanded. A change that moves these numbers changes the work, not just its
  cost; say so.
- Run each configuration 3 times, A B A B A B, and report the median. The M4 throttles: keep it on power, close
  other GPU users, wait between runs if numbers drift upward.
- mdlib's `md_render_bench gpu` (generated scenes, `--atoms`, `--res`, `--small`, `--look`) is for isolating one
  case. Its per-pass times come from syncing after each pass: right for comparing one pass's variants, not for
  frame totals.
- Registers and spills: only Xcode shows them (GPU capture of viamd, then the compute pipeline's statistics). Ask
  Robin for a capture when a kernel's register count matters; he reads them out. Earlier: `raster_clusters_spheres`
  was at 192 registers and spilled until the arguments came from the constant address space (`md_args_ub`); now 126
  registers, 16 bytes spilled.

Never measure performance on a software rasteriser (llvmpipe/lavapipe): correctness only, on small data.

### Logging

Keep a log in your branch (`benchmark/tuning_log.md` in mdlib) with one row per experiment: revision, the change,
frame ms (`--gpu-times off`, median of 3), the kernels' ms that moved (`--gpu-times on`), the raster's counts if
they moved, tests, kept or reverted, and why. Robin reads this; write it for him, plainly.

## Where things stand

H1N1 whole, 14M atoms, 2720 x 1344, M4, spinning, no level of detail:

| compute raster up to | frame, GPU times off |
|---|---|
| 2 px | 37.6 ms |
| 3 px | 26.7 ms |
| 4 px | 19.3 ms |
| 5 px | 14.4 ms |
| 6 px | 14.2 ms |
| 7 px | 14.3 ms |

At 8 px with level of detail at 2 px (mdlib f0096a65, the old visible set): 14.8 ms a frame. Per kernel (timed, at
8 px): `raster_clusters_spheres` 8.1 ms, the hardware passes (`raster1` + `raster2`) 1.2 ms with nothing drawn in
them, md_compose 1.7 ms, md_post 1.15 ms, `cull_clusters` 0.34 ms, `resolve_small` 0.3 ms, `mask_visible` 0.2 ms.
Phase 1 draws 3.0M spheres of 14.9M, of which ~0.42M won a pixel; phase 2 0.18M. First get a trustworthy
breakdown (`--gpu-times on`, its sum against the frame) and report it before changing anything.

A hardware sphere costs ~12 ns from 2 to 8 px on the M4 whatever its size (per primitive, not per pixel); a
compute one ~2.3 ns. Where hardware starts to win above 8 px is not measured: zoom in (atoms 10 to 40 px) and sweep
`--small-px` to find it.

## Leads (check each in the code first; measure before believing any of them)

Compute raster (`small_pixels`, `raster_clusters_k`; per-block and per-element work first, see above):
- Per pixel it runs a binary search over the group's prefix sums, builds a ray (`pixel_ray`), intersects
  (`sphere_hit`), converts to depth (`clip_depth`), and does a 64-bit atomic. At 2 to 8 px most spheres cover few
  pixels: a sphere's per-pixel work could be a few FMAs on coefficients set up once per sphere (its screen-space
  quadric and depth), not a ray per pixel.
- The pre-check (`gs_dn`, a plain load of the pixel's depth against the sphere's nearest depth) skips the hit; it
  is what makes phase 2 cheap. Is it before or after the costly part in every path?
- The group shares pixels out across 64 lanes; for small, similar spheres one lane per sphere looping over its own
  few pixels may beat the binary search. Measure both on H1N1 and on a close-up.
- Groupshared use (2608 B) and registers set occupancy.
- `small_tiles`: tile marks for the resolve, atomics per group. Is it a measurable share?

Hardware spheres (`sphere_vs`/`sphere_fs`):
- ~12 ns per sphere regardless of size: the vertex side and primitive set-up, not the fragments. Look at what each
  vertex recomputes that is per sphere, and at the quad's vertex count.
- The fragment stage writes depth: without a conservative depth qualifier the GPU cannot reject fragments early.
  Check what the generated Metal declares.

Pipeline:
- `raster1` and `raster2` cost 1.2 ms when nothing is drawn in hardware: the merge of `vis64` and the load/store
  of four colour targets and depth at full size, twice. Fewer targets, or a compute path writing the targets when
  no hardware draw exists, or one hardware pass instead of two.
- `hiz_reduce` is 11 dispatches; `mask_visible`, `resolve_small` and the new `vis_won_*` each read every pixel:
  candidates for merging.

When a lead turns out wrong, log why. That is as useful to Robin as a win.
