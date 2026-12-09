# md_render tuning log (M4 Pro, H1N1)

H1N1 workspace, 14M atoms, `viamd --bench h1n1.via --size 1360x694 --warmup 100 --frames 300 --spin 0.06`
(2720 x 1340 rendered). The frame column is `--gpu-times off`, median of 3, A B alternating. Kernel times
are from every GPU operation timed (local diagnostic: `VIAMD_GPU_SAMPLE=1`, the raw samples dumped per
frame), median over 200 frames, two runs each: raster_clusters_spheres split into its two calls,
phase 1 (p1) and phase 2 (p2). Those runs repeat to about ±0.01 ms. The frame times carry more noise.

**The Mac was on battery for all of these runs** (no low power mode). The clocks dropped by about 40%
for a while in the middle (one run of the base at p1 6.9 ms against 4.75). Only compare numbers taken
side by side.

| # | revision (mdlib) | change | frame ms (base -> change) | kernels that moved (ms) | counts | tests | kept |
|---|---|---|---|---|---|---|---|
| 0 | cae175c3 -> be5e8eb2 | GPU timestamps: sample buffer 3 x 4096 timestamps (98 KB) over the M4 Pro's 32 KB limit, so none was made. Every timed op was a command buffer of its own, timed with whatever ran beside it. Samples now in a ring of 1024 ops. Calibration and a race on taking timings fixed along with it. | 16.1 -> 14.7 (GPU times on) | kernels' sum 112.4 -> 13.8 in the frame; hiz_reduce 38.7 -> 0.09, raster_clusters_capsules (no capsules) 9.7 -> 0 | - | render 80/82*, gpu, gpu_render all | yes |
| 1 | be5e8eb2 + patch | small_pixels' prefix sum by wave sums: 2 barriers in place of 13 | 14.38 -> 14.20 (noise) | p1 4.55-4.59 -> 4.55-4.56, p2 same | - | 80/82* | no: no measurable change. The barriers are not the cost. |
| 2 | be5e8eb2 + patch | small_mark: a plain read of the tile's bit before the atomic OR | - | p1 4.74 -> 4.74, p2 3.52 -> 3.53 | - | 80/82* | no: no change. See the probes below: the marks cost 0.4 ms, but not in contention. |
| 3 | be5e8eb2 + patch | small_pixels: row and column of a candidate by a float divide and an exact correction, not integer / and % | - | p1 6.86 -> 6.67 (in the slow-clock period; about -0.15 at full clock?) | - | not run | not yet: small; to remeasure on power |
| 4 | e7b74681 | small_prepare's pixel box: the exact rectangle moved by the jitter (jx, jy, in ViewData's pad words), not widened by max(jx, jy) on all sides | 14.90 -> 14.27 | p1 4.77 -> 4.20, p2 3.54 -> 3.52 | unchanged in kind (they drift run to run) | 80/82* | yes |

| 5 | e7b74681 + patch | statistics (outside, faded, occluded, drawn) a byte each, one wave sum each to groupshared, one atomic a counter a group (between barriers; then after the pixel loop) | - | p1 4.19 -> 4.36; after the pixels 4.19 -> 4.29 | - | 80/82* | no: slower both ways. R1's 0.35 ms was not the atomics (see below) |
| 6 | e7b74681 + patch | phase 2: the THIN fade (key, key's point, its attribute) only for spheres still drawn after the tests; outside or occluded the lane's outcome is the same | - | p2 3.50 -> 3.54 | faded 1.12M -> 0.78M, occluded up as much | render.fade_thin_hands_over fails | no |
| 7 | e7b74681 + patch | the pixel loop reads the view from the argument buffer (constant) instead of the kernel's copy | - | p1 4.20 -> 4.19 | - | not run | no: no change |
| 8 | (this commit) | change 3 again, on power | - | p1 4.20 -> 4.13, 4.26 -> 4.19, 4.18 -> 4.11 | - | 80/82* | yes |

| 9 | 1e7c741d + patch | statistics packed a byte each into one wave sum, the first lane's atomics (no groupshared) | - | p1 4.12 -> 4.11, p2 3.49 -> 3.53 (R1, none at all, on the same runs: p1 3.94, p2 3.32) | - | not run | no: the statistics' 0.35 ms is in having them at all, not in how they are counted |
| 10 | 1e7c741d + patch | raster_clusters: G groups taking blocks in turn (finalize launches min(blocks, G), the kernel strides by G) in place of a group a block | - | G 4096: p1 4.13 -> 4.27; G 16384: p1 4.13 -> 4.17; p2 the same (quiet GPU) | - | not run | no: the launch limiter (below) is not lifted by fewer, longer groups |

| 11 | 3838c9ba + patch | V1: hiz_occluded's level size in closed form (no loop) | - | p1 4.10 -> 4.12, p2 3.48 -> 3.45 | - | not run | no: within noise |
| 12 | (this commit) | V3: the lists (vis64, cr, ctiles, counters) loaded at their use from the arguments, not held through the block | - | p1 4.10 -> 3.99 / 4.11 -> 4.00, p2 3.48 -> 3.40 / 3.50 -> 3.41 | - | 80/82* | yes. Registers: to read (Xcode) |
| 13 | V3 + patch | V4: the Lists wrapper for elem_role / elem_age_write likewise | - | p1 4.00 -> 4.01, p2 3.41 -> 3.42 | - | not run | no |

| 14 | 8e856e1f + patch | VC / VE again at 110 registers: the view from the arguments in the pixel loop / everywhere | - | p1 4.04 -> 4.01, 3.99 -> 4.01; p2 noise | - | not run | no |
| 15 | 43a1023e | raster_clusters_k: no per-element pyramid test, every element of a kept cluster in the set | overview 13.50 -> 11.93; close-up (--zoom 2) 18.73 -> 20.37 | overview p1 3.98 -> 4.29, p2 3.40 -> 1.36 | overview: set 203k -> 103k blocks, clusters occluded 92k -> 197k; close-up: phase 1 compute 0.19M -> 1.87M | 80/82* | replaced by 17 |
| 16 | 43a1023e + patch | element_pass: occluded hardware elements kept in the set (the same idea, for the hardware cull) | close-up 19.5 -> 25.5 | - | hardware 459k -> 843k a frame | not run | no: a hardware sphere costs ~12 ns hidden or not |
| 17 | 02938665 | the per-element test back for drawing; the set keeps an occluded element when its wave of 32 has 4 or more seen | overview 13.48 -> 12.11, close-up 18.56 -> 18.65 (thresholds 8: 12.48 / 18.65, 16: 13.07 / 18.58) | - | - | 80/82* | yes |
| 18 | 02938665 + patch | element_geo_k (spheres): the fade before the position, a faded element loading none | - | p1 3.50 -> 3.52, p2 2.53 -> 2.57 | - | not run | no |

| 19 | 504729c3 | hardware spheres: the quad a triangle strip of 4 vertices, not a list of 6 (sphere_vs ran its whole set-up at each) | close-up 19.54 -> 16.94; overview 12.15 -> 12.10 | - | - | 80/82*, gpu_render all | yes |
| 20 | 73f2d328 | sphere_fs reads cv_prev's columns from the arguments; 12 floats fewer a vertex | close-up 16.52 -> 15.18 | - | - | 80/82*, gpu_render all | yes |
| 21 | (this commit) | the sphere's finished colour packed RGBA8 in a uint (exact: forward_matches_resolve colour 0 off); 3 floats fewer | close-up 15.14 -> 14.64 | - | - | 80/82*, gpu_render all | yes |

| 22 | (this commit) | capsules and polygons: cv_prev's columns from the arguments (12 floats fewer a vertex; SplineV too); a capsule's two end colours packed RGBA8 (6 fewer) | md_render_bench licorice, near: camera raster 16.47 -> 12.39 (best), raster1 ~15 -> ~10 | - | - | 80/82*, gpu_render all | yes |

\* render.depth_only and render.mol_clusters_follow_the_solvent fail at cae175c3 already, the same way.

## Where raster_clusters_spheres' time goes (be5e8eb2)

p1 4.75 ms: ~200k blocks, ~3.0M spheres drawn. p2 3.52 ms: ~210k blocks, ~0.15-0.2M drawn; it retests
~12.6M elements (the visible set's blocks) and finds ~10.5M of them occluded one by one.

I measured each part by leaving it out, where that leaves the work unchanged (R), or by doing it twice, where a second
time is harmless (D):

| probe | p1 | p2 |
|---|---|---|
| R1: no statistics wave_counts (4 counters, an atomic per wave each) | -0.18 | -0.17 |
| R2: no tile marks for the resolve (small_mark) | -0.31 | -0.10 |
| D1: elem_age_write twice (atomic AND per lane) | - | +0.20 |
| D2: small_pixels twice (the atomic max is idempotent) | +2.18 | +0.13 |
| D3: element set-up + bounds + pyramid test once more (a neighbour: cache-warm, an underestimate) | +0.55 | +0.90 |

Phase 1's pixels (a diagnostic count, per frame): ~45M candidate pixel centres in the boxes, 12.7M (28%)
past the depth pre-check, 5.9M hits, 5.5M atomics. So the pixel loop's ~2.2 ms goes mostly on candidates that
the pre-check throws away: the binary search, the divide, and a device read for each. Change 4 cut
the candidates.

## Notes

- The bookkeeping atomics (statistics, tile marks, ages) are ~1 ms of the 8.3. Contention is not the cost
  (change 2). The likely cost is the latency of an atomic that returns a value, held at the next barrier.
- `ViewData` reaches the pixel loop as a `thread*` to a copy the kernel makes at entry
  (`Args_0 _S244 = md_args_value_0(...)` in the generated Metal). Whether that costs registers, only
  Xcode's pipeline statistics can tell.
- xctrace's GPU counters instrument records only "RT Unit Active" without a template that names a
  counter set (Performance Limiters). That template has to be saved from Instruments' GUI.

## Occupancy (on power, e7b74681)

raster_clusters_spheres is latency-bound. More groupshared memory a group (an unused array, so
fewer groups fit a core) slows it from a knee on. Below that knee something else, presumably
registers, sets its occupancy:

| groupshared a group | p1 | p2 |
|---|---|---|
| 2.6 KB (as it is) | 4.20 | 3.51 |
| 4.6 KB | 4.22 | 3.51 |
| 6.7 KB | 4.65 | 3.79 |
| 8.8 KB | 6.00 | 4.88 |
| 10.8 KB | 7.63 | 6.20 |

The changes that only removed or added code moved its time more than their work would
explain: R1 (no statistics) -0.35 ms, the fade off -0.13 / -0.26 ms, while changes 5 and 6
added code that rarely runs and were slower. That fits a register count that sets the
occupancy. Next: the register count and spills of raster_clusters_spheres from an Xcode
capture, to see whether a register or two less would let more groups fit a core.

## Pipeline (to discuss)

raster1 and raster2 (0.46 + 0.72 ms on H1N1 with nothing drawn in hardware) are the loads, clears
and stores of the four colour targets and depth at 2720 x 1340. That is about 32 B a pixel each
way, bandwidth alone. An indirect draw with a count of 0 does not spare a pass those, and
the CPU cannot know the lists are empty. Options: the pyramid built from vis64 and phase 1's
hardware draws, so that raster1 needs no merge or colour; or one hardware pass after phase 2,
with phase 1's hardware draws into depth alone.

## Xcode's counters (Robin's capture, HEAD 1e7c741d)

raster_clusters_spheres: 126 registers, 16 bytes spilled. Phase 2's compute encoder, which holds it,
hiz_reduce and the cull: Compute Shader Launch Limiter 95% (utilization 0.7%), Kernel Occupancy
26.7% (occupancy manager's target 30%), Instruction Throughput Limiter 54%, Integer and
Conditional Limiter 46% (67% of the ALU instructions are integer/conditional), ALU utilization
29%, L1 / last level cache / MMU limiters 6 / 3 / 1%. It is not bound by memory. Low occupancy and
the launch limiter go together, and launching fewer groups that each take many blocks (change
10) did not help. So the lever left is registers (occupancy) and the integer and control work a
block costs.

## Reading registers offline (tried, not found)

`applegpu-nt -arch applegpu_g16s -platform_version macos 27.0 27.1 -N <pipelines.mtlp-json> <lib.metallib> -o out`
(or `metal-tt`) makes the M4 Pro's native code offline. The Mach-O it holds has __GPU_METADATA, and
__GPU_STATS_MD and __GPU_REMARKS_MD come out empty. There is no disassembler for agx3, and I found no
option or AGC_* variable that prints the "[Performance Stats] ... Registers" line the plugin carries.
Registers still come from Xcode.

## Registers (Robin's readings, Xcode)

raster_clusters_spheres: 126 and 16 B spilled at 1e7c741d; 110 and 16 B at c834102c (change 12). On
c834102c with one part left out (diagnostic builds, wrong pictures): without the fade 98, without
the pixel loop 112, without phase 2's pyramid test 118, all still 16 B spilled. The fade holds the
peak. Reordering it (change 18) does not lower it. The 16 B are common to all four.

## Views

`--zoom` moves the camera toward the view's pivot, the capsid's centre on H1N1: above about 2 the
camera is inside. `--zoom 2` is the close-up, just outside (0.41M spheres drawn in hardware, 0.2M in
compute). There, the hardware spheres cost most of the frame (18.6 ms).

## Hardware spheres (a first pass)

On the M4 Pro a hardware sphere's cost follows from its vertex stage and how much it outputs, not from
its fragments. sphere_fs declares [[depth(less)]] (early depth rejection is possible). The three
changes above took the close-up (--zoom 2) from 19.54 to 14.64 ms. Left: 18 floats of output a
vertex (pos, sph, idv, state, pcen, jit), and the vertex stage still runs a sphere's whole set-up 4
times. Capsules: the same two output cuts (change 22). A capsule's proxy is already a 4-corner image-plane quad
(capsule_quad_corner, indexed); the 8-corner box with 36 indices is the splines' and polygons'.

## Splines: what is manifested, and subsampling at a distance

H1N1's cartoon overflowed L_HW2 (spline parts: a 4-byte entry and a 320-byte record each, capped at 256 MB:
828,504 parts) by 638k parts a raster; which ones were lost changed with every raster (the flicker). About 1M
of the 1.46M parts are the lipids' tails (spline tubes), 460k the proteins' residues.

**Occlusion oracle** (a diagnostic in viamd, not committed): protein residues under boxes of N residues that a
lipids-only depth occludes, at H1N1's overview. Exact per-pixel test / today's 2 x 2 texel pyramid test:
whole molecule (~570 residues) 6.2% / 0.2%, 64 residues 28.9% / 17.2%, 16: 35.6% / 26.1%, 1: 40.3% / 37.6%.
Today's cluster tier culls ~7% of the spline parts in the lipids + cartoon scene.

**Subsampling** (md_render_debug_spline_stride; 82a076cc per point, 813ce22f per cluster): a stride per spline
cluster (1, 2, 4, 8) decided once per raster in cull_clusters; a point kept at its spline's and its cluster's ends
and at multiples of the stride; the rest dropped by the cull before anything of them is made. Refit pads spline
clusters with the 9 (17) points a subsampled part may reach past their ends. All cartoon, spin 0.5, 256 MB cap:

| threshold | dropped as LOD | parts drawn | overflow | frame ms |
|---|---|---|---|---|
| off | 0 | 1.49M | 638k | 22.4 (incomplete) |
| 4 px | 890k | 595k | 0 | 23.0 |
| 8 px | 1.07M | 415k | 0 | 20.2 |
| 12 px | 1.09M | 393k | 0 | 19.7 |

The resolve (a467cc13): a subsampled part's record and kept neighbours from a per-part map (Lists.smap) that
spline_records writes, in place of the part made again and its neighbours walked to per pixel:
resolve_heavy 1.63 -> 0.40 ms at 8 px (spline_records +0.07 ms).

Open: the handover when a cluster's stride changes (popping); the threshold's meaning (a quarter of the
longest part's box: compact shapes subsample more than their points' spacing); the API (a style, not a debug
switch); the walk is left in the cull, the records and the state lists' draws (once a part, not per pixel).

## Splines: the default, the blend, the overflow (4fda6d40 .. 51dcc6c6)

- The blend (4fda6d40): a cluster's level is continuous; its control points move toward the next stride's
  subdivision (dropped ones on their neighbours' midpoints, kept ones at (prev + 6 q + next) / 8), so at blend 1 the
  curve is the next stride's. Its profile likewise (51dcc6c6). render.spline_subsampling_blends (the threshold swept
  1 to 16 px, ribbons stepping between wide and narrow): pixels changed a step at most 482 without the blend, 196
  with the points', 133 with the profile's too.
- The default (6f008c37): 8 px with the blend looks as 4 px without it (Robin, a high-resolution screen). H1N1:
  all cartoon 22.7 ms with 638k parts lost to the cap -> 18.9 ms, none lost; lipids spacefill + proteins cartoon
  25.2 -> 17.4 ms (17.65 with the profile's blend).
- The overflow (6522311b): spline parts past the records' list (256 MB) drawn from a list without records
  (hw2x, made again in their fragments), not lost; a list at its most and short logged once. All cartoon,
  unsubsampled: 1.47M parts drawn, 51.6 ms (22.7 with 638k lost).
- Tests that check the full curve exact at a distance turn the subsampling off while they run:
  far_from_the_eye, mol_cartoon_backbone, spline_straight_parts.
