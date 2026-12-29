# Graphics: open items

## Particle page store

- The store's leaf-page requests (`paged-cull-wants`) and its predicted records ignore an object's distance range: pages
  written and room kept for copies the cull drops (a far layer asking for near leaves).
- An update interrupted after a reset (a member that fails to build, a cancelled task) keeps `list` and `currentProps`
  of the list before it, so the next update diffs against pages the empty store no longer has
  (`repr/particles/representation/target/paged.ts`, `update`): take the new list's identity at the reset, or reset again
  on the next update.
- A page moved in place keeps its store indices: the boundary's spread, the dither and the time fades are keyed by them,
  so a page removed and added again jumps its copies' fades.
- A view within a particle budget (`maxParticles`, off by default) settles by the camera's path: the budget step goes a
  level finer only where the need times a predicted growth of 8 fits (`paged-cull.ts`). The policy is open: probe one
  step finer on a still view, a strict budget, or the cap decides (`levels-of-detail.md` §6 changed).
- A stage's fallback is never really unmade: the store marks every stage made, and `predictRecords` and `stageRanges`
  ignore `drawnStage`. Needed before stages are made on demand.
- Orthographic ranges: the stage before the view's gets [−far, 0], so a member behind the camera plane wants a stage
  never drawn; give earlier stages an empty range. An empty sphere level's range ([x, x]) can be wanted, never picked.
- A copy's level start in doubles against f32: the CPU's `d / scale` can put a copy a level off the cull's at a start.
- One coarse base a share: an object of another pixel size splits its copies at the first sphere member's base.
- The store's CPU part of a frame is 1 to 2 ms over off it with thousands of targets (stages predicted a target and
  stage): from reading, not profiled again.
- A view needing more than all the room the store keeps for copies leaves some out for a frame; a group of copies
  dropped by a cull's first run alone may be drawn twice for a frame (suspected).
- The copies counted by class (`readDrawnLevels`) are more than drawn where the index slots run out.
- A tile set's sphere depends on whether its list's boundary was computed before: looser where not.
- Marks and loci are the list before's while an untiled list's first order by tile is pending.
- Room freed by a surface held for a reader is not told (`roomMade`): a level waiting for it is made at the next view.
- Not compared on and off the store: trajectories, shapes, volumes, wiggle, illumination, stereo.
- Switching a representation from off the store to on it has crashed the viewer's controls once (reading `color` of the
  particle representation's params): not looked into.
- A copy's resident data is 44 bytes (1,385 MB in the full yeast cell); 12 of them index words that may be derivable.
- The occluder pass takes 3 to 5 ms of GPU time in `isg_mature` and `yeast_atoms_3x3x3`, 0.3 in the full cell: unknown.
- The arena's free pages read back stay short where pages are returned while a read is in flight.
- `tiles.test.ts`' camera cases wait by the real clock and fail in a large parallel run: fake timers.
- Particle targets have no ball & stick: neither the packs nor the target code have bonds.

## Levels of detail

- A sphere target's far level of one sphere a copy, from `lodFarPixels` as the surfaces' and cartoons' octahedra, in the
  same sphere objects: its coarsest level is now the chain's last stride (343), about 5,000 spheres a copy of a 1.7
  M-atom target.
- Marking draws the marked copies alone: a region of the marked copies a stage in the cull, a marked copy in a fade by
  the same dither (else its outline doubles).
- A placed store occludes; a placement with a scale scales the stages' errors and reaches.
- Order so a stride cannot draw a pattern: a level keeps every stride-th item in the data's order (a row lattice draws
  lines; lipids keep the same bead). Reorder each target's sites once at load (Morton), picks and labels through a
  remap; copies taken by order (a coarse sample, a budget, a stride) in a spatial or hashed order.
- A moving instance's spread factor is keyed by placement: it re-rolls every 1/8 Å moved and flickers inside a band. The
  alternative is a stable id the copy keeps in every object that draws it.
- An object's own distance range set without an update (`lod` → `uLod` by a setter).
- Clips that remove a point only where every clip object does: a stage's grown reach tested by it.
- The tint is a list's first target's level (`uLodIndex`); a merged object's others may draw another.
- Two structure representations' band by one distance: each fragment takes its own (`fadeLod`), so a surface over a
  cartoon splits a few Å off (particle targets fade by the copy, `lodFadeBy`). Measure on a large structure first.
- Combined fade modes (dither and size on one side) as two flags; both sides dithered and sized dip the band's volume.
- Band details: the sphere raster's off-store band by `lodAt` where impostors take `levelRangeFade`; off-store bands not
  clamped before the previous boundary (`LodView.getRange`); `cutMeshLodLevels` and `conformLodLevels` drop `fadeMode`,
  `fadeBy` and `overlap`; the Automatic Detail cartoon discards past 150 Å where its draws are not culled.
- Band tests: a band's end checked only as positive; the target-levels settle loop on real timers; gaussian, molecular
  and sites targets' band params, and levels drawn as their own objects off the store, untested.
- Regions by what is drawn for spheres' levels, and bands by each part's distance: full regions still.
- The raster's buffers released as a scene shrinks, by a policy (budget, cooldown).
- Lumps by depth against full detail: the headless harness reads no depth; SSIM and blurred luma stand in.
- A colour by a data column a copy: one read every kind does.
- No page on levels of detail in `apps/docs`.

## Vertex arenas

- An arena's triangle buffer is made smaller only down to its last range in use (`trimTriangleBuffer`, no compaction): a
  surface in its second half holds the whole. In a test's leavings (1.9 M triangles, 23 MB) 5.8 MB of it was free; at
  most the buffer less that surface, up to the storage buffer limit.

## Occlusion

- A list's density grid holds all its particles: targets a representation does not draw still hide what is behind.
- A density grid is misplaced where the camera has a scale (XR).
- `auto` GPU culling of 500 to 850 targets just over 50,000 copies, and of structures of 500 units on: not measured.

## Surfaces

- Caps (`solidInterior`) off the store take about 20 ms a frame close to a pack's Gaussian surface, none on it: not
  profiled.

- Surfaces made on the GPU and structures' surface levels get no volume offset (their finest is not at hand): an offset
  along the normal in the arena's marching cubes (`emitVertex`).
- Merged objects off the store are culled by the instance's bounds: coarse spheres larger than them can be cut at a
  view's edge.
- `createPolymerTraceTubeMesh` builds coarser grids without the width scale: on WebGL a cartoon narrows at each
  boundary.
- A small target without levels is gone at a grid too coarse for it (crambin at `blobSize` 200, at quality lowest); a
  structure's unit empty at its coarsest level has nothing far.
- Coarse models drawn with larger radii, at the model layer: a coarse-grained or Cα model's beads are drawn at an atom's
  radius (thin chains, beads apart). An offset or radius of its own for every surface and spacefill representation;
  where it is set (the model, the size theme, the representations' defaults) is open.
- Solid interior slow near in the yeast cell (blob and Gaussian): 25 to 29 frames/s and a 2.9 s block once.
- Gaussian surfaces at the default quality near in the yeast cell: 31 to 37 ms of the CPU a frame turning.
- Batches of units of 20 to 50 atoms at 0.4 to 0.5 Å may run short of bricks: extracted again.
- Sites not quantized (mmCIF) are gathered on the CPU.

## Switching representations

- The raster's least chunks past the largest buffer (about 67 M) leave copies out; copies at two levels over both culls
  may exceed the room kept for a frame (from reading).
- A transform set during a switch reaches what is drawn only at its end.
- What two representations of a list need made once; a representation a copy; one copy of a list's atoms, poses and
  colors for several representations (set aside: "No sharing yet").
- The longest blocks of a load: one target of very many copies, a batch's extraction (0.25 to 0.5 s), the arena's table
  ranges once (`allocateTableRange`).

## WebGPU backend

- Layers and textures updated between two passes of one submission are written in place: the draws recorded before show
  them too (their vertices, indices and counts don't, `_spec/webgpu.md` §1).
- A canvas texture a host takes itself and wraps (`wrapTarget`) before the context's first pass of a frame is not known
  as the canvas's: not saved by `setPreserveDrawingBuffer`.

## Geometry export

- All copies of a page store's objects are written out on the CPU at once, twice for a moment: not measured on a large
  pack.
- A surface made on the GPU and extracted again during an export is written as it is at its turn.
- WebGL's surface textures read at the start, and an export from an app's menu: untested.

## Illumination

- Rays still slip past thin things: the light that arrives on a cartoon is 3 levels of 255 too bright at rest, 9 while
  turning. Not by more looks while turning (`minSteps`): twice as many take the error from 10.8 to 10.4, for a quarter
  to a third more time.
- The denoise blurs the lights' shadows while turning; a channel of their own takes a target more. `denoiseTolerance`'s
  upper end was chosen without shadows: with them 1.5 leaves 1 to 7% less error than 2 while turning.
- What a metal mirrors of its room (`environment.md`) is dimmed by how open its surface is to all sides, not by what
  stands in the mirrored direction, and its neighbors are not seen in it: that takes rays by the material's lobe.
- Slow on a small GPU while the view turns. On an integrated one of 2 compute units (WebGPU, 1920 × 1080, 1cbs, a
  frame): a cartoon 3 ms without illumination and 35 with, spacefill 17 and 94, 57 of them the trace, with the quality
  at its least already. An idea for later, not built: where `targetFps` is missed at that quality, trace one pixel in
  four while turning and fill in the others along surfaces, as the denoise finds them; at rest and in images every
  pixel. Expected about 50 ms (spacefill) and 18 (cartoon), estimated from a frame of half the width and height. How it
  looks is open.

## Environment light

- On an integrated GPU of 2 compute units a turning frame of 1cbs as spacefill, 1920 × 1080, takes 16.4 ms without a
  room, 19.0 with its light by the normal and 21.2 mirrored as well; as cartoon 2.9, 3.2 and 3.6.
- Glass (transmission) does not mirror it.
- Not tried in a headset: that a room turns with the head, and the skybox's light with the skybox, is tested by the
  matrices alone.
- Idea: a panorama from an `.hdr` file shown brighter than white. It is made into bytes, so it ends at white on an HDR
  screen as well, and with tone mapping as a flat patch of false colors at its edge. A prototype with half floats, on
  WebGPU, without blur: a sun of 2.97 for white's 1 (display values extended; about 12 times its light), its color kept
  under tone mapping. Costs about 109 MB for 54 at 4096 × 2048; `rgb9e5` may cost none, not tried. Open: its mipmaps
  (the blur), WebGL, how glaring a large sun is on an HDR screen.

## Effects

- Past 800 lines: `passes/illumination.ts` (1,238), `passes/ssao.ts` (1,128), `illumination.wgsl.ts` (947),
  `trace.frag.ts` (821).

## Plugins on one context

- A plugin disposed on a graphics context it shares leaves the surfaces of the representations still shown in their
  arenas; deleted first, none.

## Tests

- A worker crashes (access violation, `webgpu-scene-cells` named) in about half of the full WebGPU runs on Windows; not
  reproduced by that file or by its worker's files alone.
- `color-space/linear/postprocessing/bloom/emissive` on WebGPU drew without part or all of its emissive glow twice,
  right when run again: cause unknown.
