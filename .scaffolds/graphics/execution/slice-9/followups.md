# Followups: slice-9

Out of this work, each to be built apart so that it holds under the ladder's stages.

- **A page moved in place keeps its store indices**: the boundary's spread, the dither and the time fades are keyed by
  them; a page removed and added again jumps its copies' fades.
- **Marking draws the marked copies alone**: in the cull, a region of the marked copies a stage, not a CPU list an
  object (the CPU does not know a copy's stage); a marked copy in a fade by the same dither, or its outline doubles.
- **A placed store occludes**: one design with "a copy occludes whatever draws it"; a placement with a scale scales
  the stages' errors and reaches, so placement is kept apart from the poses (`slice-6`'s concerns).
- **Sites strided in their data's order stripe a lattice** at step 7 (strides 4, 12, 48 on a sheet's rows): packs are
  in spatial order always, mmCIF only by its option; whether to order every reader's sites, or warn.
- **Lumps by depth against full detail** (Å a pixel): the headless harness reads no depth; SSIM and blurred luma
  stand in.
- **The raster's buffers released** as a scene shrinks, by the stages' policy (budget, cooldown); before FAR.
- **A colour by a data column a copy**: one read every kind does, the store's layer by store index.
- **An object's own distance range set without an update** (`lod` → `uLod` by a setter).
- **Clips that remove a point only where every clip object does**: a stage's grown reach and the copy's merged stage
  (`slice-10`) tested by it.
- **Tiles of a sheet**: a sheet that is one copy split into members by region, or copies of a patch.
- **A view within a particle budget settles by its path**: the cull's budget steps a level finer only where the need
  times a predicted growth of 8 fits (`paged-cull.ts`' budget step), so needs between two biases settle at either, by
  the camera's path; against §6 (the budget may delay, never decide). Off by default (`maxParticles` 0). A policy, the
  author's, left open: probe one step finer on a still view (the finest that fits, a frame over the budget when a probe
  fails), a strict budget (every path settles coarser), or the cap decides (§6 changed). The failing test is
  `cd5f0acb7` on `lane/slice-9-repro-settle`, merged with its fix. Local to the budget step: no format, no public API.
- **Order so a stride cannot draw a pattern**: a level keeps every stride-th item in the data's order, so a row
  lattice whose rows are a multiple of the stride draws lines, and lipids of 5–20 beads keep the same bead (one leaflet,
  tails only). Each target's sites reordered once at load (Morton, as the volume dots do), picks and labels through a
  remap (a 4 B index a site, or the data stored reordered). The author: the same holds for instance positions:
  wherever copies are taken by order (a coarse sample of copies, copies dropped by a budget or a stride), their order
  is spatial or hashed, never the source's rows.
- **A moving instance's spread factor**: keyed by placement, so it re-rolls every 1/8 Å a moving instance moves and
  flickers between levels inside a boundary's band (a drag is not hashed). The author at GATE 1: "Left keyed by
  placement for now". The alternative: a stable id the copy keeps in every object that draws it (not an object's
  index), a value a copy carried to every pass.

## A stage's fallback, really unmade (REVIEW-MAP's finding 4)

The store marks every stage made, so the fallback runs in tests alone; `predictRecords` and `stageRanges` ignore
`drawnStage`, so a copy sent to another stage's block is neither predicted nor drawn. Needed before stages are made on
demand.

## Surfaces made on the GPU and structures' surface levels, corrected (CORRECT)

Their finest level is not at hand when a coarser one is made, so no volume offset; `α · grid` varies by shape at 8 Å
(−1.26 to +0.47 Å). The clean fix: an offset along the normal in the arena's marching cubes (`emitVertex`), passed in
by its callers.

## Merged objects off the store, culled by the instance's bounds (CORRECT)

Coarse spheres larger than the instance's bounds can be cut at a view's edge there; the store culls by the stage's
reach.

## Tubes corrected on WebGL (REVIEW-CORRECT-2)

`createPolymerTraceTubeMesh` (a target's cartoon where no tubes are drawn) builds coarser grids without the width
scale: on WebGL a cartoon still narrows at each boundary, and the backends differ.
- **Orthographic ranges in the page store**: the stage before the view's gets [−far, 0], so a member reaching behind
  the camera plane wants a stage never drawn, and an instance at a negative depth gets none where the view's stage is
  the first; give earlier stages an empty range.
- **An empty sphere level's range** ([x, x], where a level starts at the next one's start) can be wanted, never
  picked: skip a stage whose ends are equal.
- **A copy's level start in doubles against f32**: the CPU's `d / scale` can put a copy a level off the cull's exactly
  at a start; the halvings agree, the division is not tested.
- **One coarse base a share**: an object of another pixel size in the store splits its copies at the first sphere
  member's base (more spheres, never wrong sizes).
- **Two representations' band by one distance**: off the store each fragment takes its own distance (`fadeLod`), so a
  surface over a cartoon computes its side of the band at its own depth, a few Å nearer than the cartoon's: the split is
  not exact by that gap. Not visible on 3PQR with the Automatic Detail preset; measure on a large structure before a
  fix (a shared distance per group, or the bands wider than the gap).
- **Combined fade modes** (dither and size on one side): the mode as two flags, not a fourth code; the raster's code
  takes its dither bit from `t` (13 bits). Both sides dithered and sized dip the band's apparent volume: a milder size
  range (from 0.7, not 0) to be tried.
- **FADES' review, low**: the sphere raster's off-store band by `lodAt` (a size fade by the range's min) where the
  impostors take `levelRangeFade` (latent: sphere levels have no fade); off-store bands not clamped before the previous
  boundary (`LodView.getRange`: overdraw at `lodFade` near 0.5 with levels under 2× apart); `cutMeshLodLevels` and
  `conformLodLevels` dropping `fadeMode`, `fadeBy` or `overlap` (latent); the Automatic Detail cartoon's range a
  fragment discard past 150 Å where its level draws are not culled by it (unmeasured).
- **FADES' tests**: the by-part store test checks a band's end only as positive; the target-levels settle loop reads
  real timers and keeps its last image unasserted; the quick Dawn representatives of `fadeBy` and the modes render
  several scenarios (medium by the lanes' rule); gaussian, molecular and sites targets' band params, and levels drawn
  as their own objects off the store, untested; the store's stale define not shown failing before its fix.
- **RESIDENT: the page store's draws**: spacefill on the store about 100 ms a frame against 15 off it (the author's
  figures): where that goes is not profiled.
- **RESIDENT: a copy's data smaller**: 1,385 MB in the full cell, 44 bytes a copy; 12 of them index words that may be
  derivable (up to about 380 MB).
- **RESIDENT: regions by what is drawn for spheres' levels** (a copy at several) **and bands by each part's distance**:
  full regions still.
- **RESIDENT: longest blocks of a load**: one target of very many copies (its transforms and colors in one go), a batch's
  extraction recorded (0.25–0.5 s, most of it buffers made), 0.5 s once in the arena's table ranges
  (`allocateTableRange`).
- **RESIDENT: the occluder pass** takes 3 to 5 ms of GPU time in `isg_mature` and `yeast_atoms_3x3x3`, 0.3 in the full
  cell: why is not known.
- **RESIDENT: the arena's free pages read back stay short** where pages are returned while a read is in flight, until the
  next extraction there: it only grows sooner, but a quiet list keeps the count.
- **RESIDENT: `tiles.test.ts`'s camera cases wait by the real clock** and fail in a large parallel run: fake timers.
- **BLOBS: a small target gone at a grid too coarse for it**, without levels: an empty surface (crambin at `blobSize`
  200, and at quality lowest; seen on the CPU, the GPU not tried). Older than the thread. With levels it stays an
  octahedron near too; a structure's unit empty at its coarsest level has nothing far (from reading).
- **BLOBS: solid interior slow near** (the yeast cell, blob and Gaussian surfaces alike): 25 to 29 frames/s and a block of
  2.9 s once, 60 and none without it. Not profiled.
- **Visual: `color-space/linear/postprocessing/bloom/emissive` on WebGPU drew no emissive glow once** in eight runs (all
  profiles at once; four runs of the WebGPU profile and three of the case alone pass). Cause unknown.
- **The page store's loading**: the yeast cell in 24 s, 2.5 off it. Not profiled.
- **Sites not quantized** (mmCIF) gathered on the CPU still.
- **ATOMS: one copy of a list's atoms for several representations**, and its poses and colors (set aside by the author:
  "No sharing yet").
- **ATOMS: batches of units of 20 to 50 atoms at 0.4 to 0.5 Å** may run short of bricks: extracted again, right but slower.
- **SWITCH: the raster's least chunks past the largest buffer** (about 67 M chunks of 2 GiB) leave copies out; and copies at
  two levels over both culls may exceed the room kept, for a frame (from reading).
- **SWITCH: a transform set during a switch** reaches what is drawn only at its end.
- **SWITCH: what both representations need made once for a list**, and **a representation a copy** (its steps 3 and 4).
- **The tint is a list's first target's level** (`uLodIndex`, `renderable.ts`): a merged object's others may draw another
  (a level one of them has no surface for). `readDrawnLevels` has each target's own.
- **No page on levels of detail in `apps/docs`.**
- **Coarse models drawn with larger radii, at the model layer**: a coarse-grained or Cα model (`Model.isCoarseGrained`;
  spacefill doubles its `sizeFactor` for it) has its beads drawn at an atom's radius, so its surfaces are thin chains
  and its spheres beads apart. An offset (or radius) of its own for every surface and spacefill representation, of
  structures and particle targets. Where it is set (the model's property, the size theme, each representation's
  defaults) is open. The levels' automatic offset ([full-size](threads/full-size.md)) keeps them from disappearing at
  coarse grids, not their look close up.
- **Gaussian surfaces at the default quality near in the yeast cell**: 31 to 37 ms of the CPU a frame turning. Not profiled.
