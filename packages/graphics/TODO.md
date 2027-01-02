# Graphics: open items

## Particle page store

- The store's leaf-page requests (`paged-cull-wants`) ignore an object's distance range: pages written and room kept for
  copies the cull drops (a far layer asking for near leaves).
- A scene's bounds differ on and off the store (`MG_1184`: radius 2,239 and 2,532 Å, centers 190 Å apart), so does the
  view a camera reset gives: off it the objects' spheres together, on it the store's own.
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
- The surfaces a target was drawn by before its props now (`TargetLevels.before`) are kept while no view draws it, past
  `lodNearMemory`: one set of them at most.
- The copies counted by class (`readDrawnLevels`) are more than drawn where the index slots run out.
- A tile set's sphere depends on whether its list's boundary was computed before: looser where not.
- Marks and loci are the list before's while an untiled list's first order by tile is pending.
- Room freed by a surface held for a reader is not told (`roomMade`): a level waiting for it is made at the next view.
- Not compared on and off the store: trajectories, shapes, volumes, wiggle, illumination, stereo.
- Switching a representation from off the store to on it has crashed the viewer's controls once (reading `color` of the
  particle representation's params): not looked into.
- The store holds a copy's pose twice, as stored and as drawn (496 and 963 MB in the full yeast cell): the rotations as
  stored could be let go once composed (240 to 350 MB), a second layout of a page.
- The store's lists of drawn copies hold room for a frame that hides nothing (1,110 MB in the full yeast cell, 21 used
  by a view at rest): less of it leaves copies out of a frame.
- What a page is of keeps the placement of the last layer that asked (`StoreNumbers.getContents`), and with it what that
  layer holds, once the layer is gone and another draws the list still.
- A list a page store refuses as it is added (rotations in a store without) leaves its pages' numbers taken.
- The occluder pass takes 3 to 5 ms of GPU time in `isg_mature` and `yeast_atoms_3x3x3`, 0.3 in the full cell: unknown.
- The arena's free pages read back stay short where pages are returned while a read is in flight.
- Lists of drawn copies grow to their need in up to three frames; an image renders four times at most for it, just
  enough in what was measured.
- With illumination a stereo view is drawn by its middle camera, and picked by an eye's that its frames do not update.
- A stereo view's samples (multi-sampling) are jittered up and down alone: the eyes' shift replaces what a sample moves
  sideways (`camera/stereo.ts`, `projection[8]`).
- A host's frame (`renderView` with a plan) after a move takes it: samples and iterations left go on over ones of the
  view before.
- The sky and the renderer's view direction, fog switch and orthographic flag go by the camera's state, not by what it
  last updated to (`Camera.lens`): where a host moves it in `frameStarted` without updating it, one frame draws both.
- A view offset a host sets on the canvas's camera is lost to the samples' (`clearJitter`): with multi-sampling the view
  is drawn whole.
- A chunk of draws that changes each frame is recorded each time where a frame has more than one submission, not drawn
  directly: `gl/renderer/draw-lists.ts` takes the submissions since it changed for frames. Counting only submissions
  that drew would do.

## Poses shared by a list's layers

- After a tour in and out the full yeast cell holds 3.1 GB on the GPU off the store (2.6 at its whole view) and 3.8 on
  it (3.4): what the tour made or grew is kept.
- WebGL holds an object's rows of its own: its memory was not measured.
- Off the store, an object of 60 % of a list, one of the other 40 %, then one of all of it hold 1.4 times its poses: the
  last joins a set only where that holds about half of what it needs, and none is put together with another later.
- A layer sized by radius shares only with objects of the same runs of particles of one radius.
- A list moved in place (its arrays written, `InstancePoses.source`) and drawn by a layer made after it is held twice
  until the layers of before are updated.
- Poses of more than 64 MB written within a frame a host encodes (`beginFrame({ encoder })`) take the last batch's
  values: `createCulledPoseExpander` writes its buffers again after a `submit`, which does nothing there.

## Levels of detail

- A particle visual's instance grid keeps the bounds of its first geometry where that is made again with the placements
  as they were: culled and switched by them (a volume's visual: `updateTransformData`, `levels-of-detail.md` §12).
- A volume's values and levels in GPU buffers made again after its `customProperties` were disposed (a particle list
  made anew, the view moved while its volumes load) are let go with the volume by the garbage collector, by nothing
  before.
- A volume's surface whose count is read back while an update runs that then fails, or that two canvases draw, is not
  updated in the scene (of the other canvas) till the next update (`setObjectsChanged`, one listener; by reading).
- An object made see-through in the middle of its representation's update (x-ray shading, an opacity below 1) is in no
  frame till the update ends: its values say another pass, the scene's lists do not yet. With or without levels.
- Dots of a volume drawn along an axis of its grid cover up to 3.6 times as much at their levels: measured along that
  view they would be too small for all others.
- Spacefill's instance grid keeps its cells as `sizeFactor` alone is raised (the object's sphere follows), till its
  geometry is made again: a copy can be culled at the view's edge while a part of its larger atoms is in view. Made
  again it would cost the geometry a step of the slider.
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
- Band tests: a band's end checked only as positive; gaussian, molecular and sites targets' band params, and levels
  drawn as their own objects off the store, untested.
- Regions by what is drawn for spheres' levels, and bands by each part's distance: full regions still.
- The raster's buffers released as a scene shrinks, by a policy (budget, cooldown).
- The first wait for a full cell's levels takes 6 to 9 s on the store, close up, of the 10 s `whenLevelsMade` waits
  (`ImageWaitTimes`): on a busy machine it ends before they are made, and says so (false).
- Lumps by depth against full detail: the headless harness reads no depth; SSIM and blurred luma stand in.
- A colour by a data column a copy: one read every kind does.
- No page on levels of detail in `apps/docs`.

## Ball & stick, cylinders

- Units moved by a state (`unitTransforms`: exploded, spinning) are put back where `cellSize`, `instanceGranularity` or
  the units' transforms change (`updateUnitsValues`, `createUnitsTransform`); the state applied again would keep them.
- The bounds of the sticks within units keep to an older size factor or size theme by up to the difference, and are
  padded by the size factor alone, whatever the sizes (`bond-intra-unit-cylinder.ts`).
- A large structure's sticks are made at once with its balls: 3J3Q (2.4M atoms, 1,356 chains) appears in about 4 s, in
  0.4 s as balls, and holds 340 MB of GPU memory more. On demand as particle targets' are.
- Bonds between units of a structure have no levels: a structure's one draw, at every distance.
- WebGL draws the sticks of a target of few copies past their end (each dropped in the vertex stage; 32 ms a frame on
  WebGPU before its cull dropped them).
- A list with templates gets balls alone on the store, larger ones in place of the sticks.
- Sticks of balls the raster draws take a draw a member (`MG_1184` 1,130 to 1,430 draws, spacefill's 265): classes for
  the raster's regions.
- A pack with templates opens as spheres, not by Automatic Detail: surfaces and cartoons need it flattened.
- A list's cartoon culled by the CPU (WebGL, or as meshes) draws a grid's cell whole: a few copies of long chains out of
  view cost up to 27 ms a frame (`isg_mature` from inside, before tubes were culled on the GPU). A structure's units:
  not measured.
- Without WebGPU a list is culled on the CPU at each frame: `MG_1184`'s surfaces, drawn while its cartoons are made, are
  a second of the 6 it opens in.
- Without WebGPU, a list's near surfaces are of all their copies after any full update (alpha, a theme), not of those
  near the view, and a view that jumps draws copies outside the region missing till they are made again.
- Without WebGPU, near surfaces and cartoons of a list: `setLevelsHeld` does not hold them; a changed quality or theme
  makes all those made again without a pause; a merge packs the normals of what it held already again (1.6 s of a 24 s
  jump in `MG_1184`), and one of many groups at once is a long frame (0.66 s for 33).
- Without WebGPU, one large molecule's surface is made without a pause: 1.7 s for each of the largest in `isg_mature`,
  most of it marching cubes.
- Opening a slab with WebGPU is 4.5 s of many small parts, none over a tenth: tubes' bounding spheres 0.37 s, their
  render objects 0.33, atoms' radii fitted to each surface grid 0.47, spheres of instances 0.24, the first commit 0.6.
- A streamed pack ordered by tiles does not draw its particles without a target.
- A target of a trace and no atoms shows as beads in ball & stick over its own cartoon: a layer's fallback range is one
  for all its targets, not by what the other layers draw of each.
- Off WebGPU a material's size factor is one for a layer's spheres: a cartoon's atoms (`fallbackSize`) and a volume
  target's dots in one list could take each other's (by reading, not seen).
- A pack's bonds are by distance, as a search finds them: the converter could write the source's (metals, alternate
  locations; none where chains overlap).
- `sticksUntil` near its most (2), and an ordinary structure's cylinders as quads: not timed.
- Not looked at: the switch from sticks to spheres in motion, the clip ghosts of a structure's ball & stick with levels.
  Picking a thin stick is untested (the tests pick atoms).
- A stick started at its thinner atom reads one size, not two (0.2 ms a frame).
- A stick's padding is of the sizes before after a change of sizes alone.
- Without `EXT_clip_control`, an emitter some angstroms behind an object thousands away glows through it
  (`emissiveDepth`); an emitter hidden far off has no kept test. Cylinders were not looked at in a headset (WebXR).

## Levels of color, cartoons

- Colors by hydrophobicity: nucleotides stored as an atom a residue take the scale's middle color; modified residues not
  known by name (MLY, CSO) their particle's.
- Shapes of lines, points and text take no color levels; a level's theme takes its defaults, no palette of one's own.
- A geometry export is by the theme alone, without color levels; an mmCIF file written of a list gives all atoms of a
  chain one sequence id.
- `siteColor` (spacefill's default) and `colorLevels` are two measures, one in place of the other.
- A surface made on the CPU has its first group's color on its far octahedron; the sphere raster and marking with color
  levels are untested.
- A list with templates draws one object a type on the store, two-sided by its first target's quality.
- Two paths' spheres change level apart: one level a copy on the store, one a sphere off it.
- `isg_mature` close up is 3 ms slower off the store than on it (26.7 and 23.7 ms), its scene's radius another on the
  two paths: not looked into.
- The records' prediction and the kernel's raster size test (`rasterized`) are compared by one placed list, not over
  random scales, distances and levels.
- A representation updated after its canvas is detached keeps coarse levels.
- A tube's shading is by half where a round profile blends into a rectangle in one chain (no such chain seen).
- A built cartoon set to two radial segments with `doubleSided` shows patches of the interior's gray: its two sides lie
  back to back, and the back faces of one are drawn over the other. A level of two segments draws none (`flat`); a mesh
  without levels does. Tubes are right.
- The full yeast cell on the store with color levels by its list's themes was not timed (the card's memory was full).
- The test packs' traces, nucleotides, secondary structure and bonds were added by scripts that are not in the
  repository, guessed from the atoms. The converter makes traces from mmCIF alone (`--traces`): of a pack without them a
  molecule has no cartoon.
- The nucleotides' own visuals keep the structure's quality up close in large structures.
- A residue of size 0 beside a cap: the tube draws nothing up to the cap, the built mesh goes on to half the neighbor's
  size (no size theme gives 0 unless told to).
- Cyclic polymers' cartoons are held by made-up rings alone: no example has one. Of a ring of two residues the tube
  draws nothing where both are at one place (a strand, a tubular helix), the built mesh a disc.
- Spheres, cylinders, lines, points and text set their color and layer varyings before `vModelPosition` (GLSL and WGSL):
  a color grid or a layer's, sampled at the model position, would read it unset. Meshes alone get those now.

## Vertex arenas

- A surface destroyed while its update waits (for its batch, or a large one's count) is extracted into ranges already
  freed, then freed again: two surfaces can get one range. Shown with a stand-in extraction, not seen in the app: state
  updates run one after another, updates not awaited (`updateForCanvas`) could reach it. A destroyed allocation should
  be skipped.
- An arena's triangle buffer is made smaller only down to its last range in use (`trimTriangleBuffer`, no compaction): a
  surface in its second half holds the whole. In a test's leavings (1.9 M triangles, 23 MB) 5.8 MB of it was free; at
  most the buffer less that surface, up to the storage buffer limit.

## Occlusion

- A list's density grid holds all its particles: targets a representation does not draw still hide what is behind.
- A density grid is misplaced where the camera has a scale (XR).
- Clip objects written into an object's values with no update of it (a host's; representations update): in one phase or
  stereo culled by the levels of the cut before, and no frame follows for what the new one uncovers.
- `webgpu-particle-target-levels.test.ts` and `webgpu-level-bands-target.test.ts` set `renderer.gpuCulling`, which is no
  setting: what they draw with it on and off is the same. The representation's `gpuCulling` is meant.
- `auto` GPU culling of 500 to 850 targets just over 50,000 copies, and of structures of 500 units on: not measured.

## Surfaces

- Surfaces made on the GPU and structures' surface levels get no volume offset (their finest is not at hand): an offset
  along the normal in the arena's marching cubes (`emitVertex`).
- Merged objects off the store are culled by the instance's bounds: coarse spheres larger than them can be cut at a
  view's edge.
- `createPolymerTraceTubeMesh` builds coarser grids without the width scale: on WebGL a cartoon narrows at each
  boundary.
- A small target without levels is gone at a grid too coarse for it (crambin at `blobSize` 200, at quality lowest).
- A structure's unit empty at its coarsest level has nothing far: scattered atoms (a unit of waters), a small unit of a
  very large structure at quality `auto` (its grid is the structure's), a small one as a blob surface.
- Units held to finer grids (`getUnitLevelProps`): structures of very many small units not timed.
- Coarse models drawn with larger radii, at the model layer: a coarse-grained or Cα model's beads are drawn at an atom's
  radius (thin chains, beads apart). An offset or radius of its own for every surface and spacefill representation;
  where it is set (the model, the size theme, the representations' defaults) is open.
- Caps (`solidInterior`): XR eyes turned against each other are culled by one near plane, out past both eyes' corners: a
  cap one eye's near plane alone cuts is missed, either's; a Simularium list's particles out of their box not capped
  (from reading).
- Gaussian surfaces at the default quality near in the yeast cell: 31 to 37 ms of the CPU a frame turning.
- Batches of units of 20 to 50 atoms at 0.4 to 0.5 Å may run short of bricks: extracted again.
- Sites not quantized (mmCIF) are gathered on the CPU.
- Without WebGPU a target's surface has no level coarser than a 4 Å grid before its octahedron (four levels a mesh, the
  octahedron one of them; the GPU's go to 32 Å): the largest targets are finely bumpy in a whole view (`isg_mature`'s
  ribosomes, 6 Å a pixel) and of more triangles than the pixels tell apart. Coarser grids in place of 2 and 4 Å for
  large targets, or more levels a mesh.

## Switching representations

- The raster's least chunks past the largest buffer (about 67 M) leave copies out; copies at two levels over both culls
  may exceed the room kept for a frame (from reading).
- A transform set during a switch reaches what is drawn only at its end.
- What two representations of a list need made once; a representation a copy. (Not one cull for a list's layers:
  `particle-store.md`.)
- A list off the store is ordered by molecule, not by place, so its groups of 64 copies are wide (4,600 Å in the median
  of a yeast cell): close up a quarter of them are looked at for a few copies. By place within a molecule they would be
  small.
- The longest blocks of a load: one target of very many copies, a batch's extraction (0.25 to 0.5 s), the arena's table
  ranges once (`allocateTableRange`).
- A page store's stage rows are keyed by how many objects share it and their counts, not by which (`writeStageRows`): an
  object replaced by one of the same counts with no cull between leaves the rows of the objects before, and both draw
  nothing. A representation's objects are made and disposed together, so not reachable today. A version of the parts,
  advanced as one is attached or detached, in the key.
- Before a host sets `setPagedStageHooks` (tests alone do): a cull of another view of an object at rest lets go of every
  stage that view does not reach (`predictedAt` is an object's, not a view's); an object that replaces one is taken to
  have made the stages that one made (`detach` leaves `making`).
- With `freezeLevels`, a sphere without levels behind the frozen camera's plane is drawn by neither the raster nor an
  impostor: the prediction squares a negative distance, the kernel clamps it at 0 (`predictStoreRecords`,
  `merged-culler.ts`).
- The prediction's near test on the store has less margin than an f32's error at large coordinates: a single sphere
  within 0.01 Å of the raster's near distance can be drawn by neither (in a model of the kernel 4 of 182,000 such at
  5,000 Å, 3,316 at 50,000 Å). Off the store the radius is padded.
- A list's one target in levels, not culled on the GPU, is told by its programs not merged alone
  (`getParticleTargetSignatures`), but drawn merged: they compile at its first draw. And surfaces made on the GPU are
  told not merged too, which none draws.

## Color and size themes

- The pLDDT and QMEAN themes offer the metrics of a structure's first model only: of several files, the others' first
  metric is taken.
- PDBe's Structure Quality Report is exported to CIF for `structure.model` only; so wwPDB's `struct-conn` is read.
- SB NCBR's charges by residue are missing for a model whose number another model of its file has too: `per-model`
  values are kept by that number (`CustomModelProperty.perModelData`), its residue sums by atom ids.
- Two structures that show the same model of a file share its values: a property set for one (SB NCBR's charge set) is
  the other's too while both show it, and after one has stepped over it (`custom-model-properties`,
  `packages/engine/core`).
- A `dynamic` property with params, set through a node over a trajectory of coordinates, stays set on the frames passed
  when it is undone: the node keeps the last frame of a model only. No bundled property is one.

## WebGPU backend

- A sphere whose center is past the far plane and whose front is not is drawn by the sphere raster and not as an
  impostor, whose quad is clipped with its center (14 pixels of a small orthographic view).
- Layers and textures updated between two passes of one submission are written in place: the draws recorded before show
  them too (their vertices, indices and counts don't, `_spec/webgpu.md` §1).
- A canvas texture a host takes itself and wraps (`wrapTarget`) before the context's first pass of a frame is not known
  as the canvas's: not saved by `setPreserveDrawingBuffer`.

## Geometry export

- All copies of a page store's objects are written out on the CPU at once, twice for a moment: not measured on a large
  pack.
- A surface made on the GPU and extracted again during an export is written as it is at its turn.
- An export of a list's surfaces made on the CPU has those a view wanted, their copies near it a second time as
  octahedra, the others as octahedra alone (its cartoons are all made first, each copy once).
- WebGL's surface textures read at the start, and an export from an app's menu: untested.

## Illumination

- Rays still slip past thin things: the light that arrives on a cartoon is 3 levels of 255 too bright at rest, 9 while
  turning. Not by more looks while turning (`minSteps`): twice as many take the error from 10.8 to 10.4, for a quarter
  to a third more time.
- The denoise blurs the lights' shadows while turning; a channel of their own takes a target more. `denoiseTolerance`'s
  upper end was chosen without shadows: with them 1.5 leaves 1 to 7% less error than 2 while turning.
- The wall that a bounced ray meets behind a front (`effects.md` §4) takes the black lines around atoms, and light by
  the ambient light alone is nearer to exact (the difference in 0–255 levels, two views: 12.6 and 14.6 without it, 9.2
  and 10.0 with). By the default lights a whole molecule seen from afar is 2 to 4 levels darker for it, and further from
  exact: 1cbs as spacefill 8.4 without and 9.0 with, as a surface 8.5 and 10.2.
- A soft dark halo stays around what stands in front of something: a front counts as solid down to the farthest back
  face behind it (`thicknessMode` `auto`), so rays that would pass between the two are stopped.
- What glows inside a larger atom, both capped by a slanted cut, glows through its cap in part or whole (WebGPU): the
  caps are ordered by 1e-7 of depth, and the rays of two quads differ by more, as do the raster's from both. Rays
  through the pixels' centers for the impostors too would settle it, and the margin of `sphere-raster.md` §4 with it.
- With `sphereRaster` `on` or `only`, the copies of an object not merged that come into view are missing from a
  multi-sampled image's first sample, as each frame's opaque pass tests them against the one before (read in the code,
  not measured; `auto`, the default, draws no such object by the raster).
- The thickness (`thicknessMode` `auto`) is still much of what a large model without a density grid takes to illuminate,
  culled from behind (`canvas.md`): a yeast cell turns in 42 to 65 ms a frame with it, with a fixed one in 23 to 35 (RTX
  4070 Ti, 2560 × 1440). On WebGL, and in an image, it draws all of the view. Half the resolution shows. Leaving out
  what is farther behind the front than a ray goes was tried and dropped: a crowded cell lost its depth.
- Light by the density grid (`effects.md §4`):
  - A cell seen from farther off is still too bright, by 15 to 27 %: shadows between molecules are weak. A thicker front
    (48 Å) helps there and costs a little close up.
  - The grid's cells show no single gap: in a yeast cell (690 Å each) the middle distances are too dark, the far ones
    too bright.
  - `HiddenDensity` was fitted to two models of packed proteins; one of other sizes or packing may take another. A front
    as thick as its own molecule would need its size at each pixel.
  - WebGL has none of it, nor has a content without a grid. A pack that is moved or made transparent goes back to the
    thickness drawn, and its light changes with it.
- What a metal mirrors of its room (`environment.md`) is dimmed by how open its surface is to all sides, not by what
  stands in the mirrored direction, and its neighbors are not seen in it: that takes rays by the material's lobe.
- Still slow on a small GPU while the view turns, one pixel in four traced (`effects.md` §4). On an integrated one of 2
  compute units (1920 × 1080, 1cbs, a frame): spacefill 60 ms on both backends, 28 of them without illumination; a
  cartoon 25 on WebGPU and 27 on WebGL, 14 without. Half of it is the scene, a sixth the denoise: fewer pixels traced
  would gain little more.
- A view that zooms in fast on such a GPU shows its move up to 0.6 s late once: its frames get several times longer
  within a few, and less is traced only after two that took too long.
- What is left on the largest models is the tracing input, 60 % of the GPU's time of a turning frame on a yeast cell (23
  of 35 ms, WebGPU, RTX 4070 Ti, 2560 × 1440) and 90 % on four of it (120 of 130). About half of it is the culling,
  which a view without illumination takes too.
- WebGL's image of a turning view close to a large model is one of a few from run to run, with nothing marked too: up to
  604 of 3.7 M pixels off by more than 13 levels of 255, scattered. The cause is not known; not seen on WebGPU.

## Environment light

- On an integrated GPU of 2 compute units a turning frame of 1cbs as spacefill, 1920 × 1080, takes 16.4 ms without a
  room, 19.0 with its light by the normal and 21.2 mirrored as well; as cartoon 2.9, 3.2 and 3.6.
- Glass (transmission) does not mirror it.
- Not tried in a headset: that a room turns with the head, and the skybox's light with the skybox, is tested by the
  matrices alone.
- No photograph read as an `.hdr` file yet, as light or as background: the ones tried were all generated.
- Idea: a panorama from an `.hdr` file shown brighter than white. It is made into bytes, so it ends at white on an HDR
  screen as well, and with tone mapping as a flat patch of false colors at its edge. A prototype with half floats, on
  WebGPU, without blur: a sun of 2.97 for white's 1 (display values extended; about 12 times its light), its color kept
  under tone mapping. Costs about 109 MB for 54 at 4096 × 2048; `rgb9e5` may cost none, not tried. Open: its mipmaps
  (the blur), WebGL, how glaring a large sun is on an HDR screen.

## Effects

- Past 800 lines: `passes/illumination.ts` (1,238), `passes/ssao.ts` (1,128), `illumination.wgsl.ts` (947),
  `trace.frag.ts` (821).

## Canvas

- The stats display (`canvas3d/helper/stats-display.ts`) is part of the canvas: an extension of its own in its place.
- A commit holds the frames for all that compiles (`holdFramesWhileCompiling`, 200 ms at most), also for what is
  requested ahead for a list's next layer: a large pack whose shaders are new is seen 0.3 s later for it (1.60, 1.30 s
  without, WebGPU). To wait for what was added alone, the canvas has to know which pending work an added object needs.
  Told by the order of the requests, frames lacked objects: one updated before the commit that adds it, and one added
  without `prepareObjects`, whose program is requested for another before the commit. That way, too, a commit with
  nothing to wait for lost its frame, surfaces made on demand and removals counted as added, and a new context counts
  its work from 0. On WebGL2 `finalizeRequired` waits for every program, whatever the hold.
- A commit while frames are held for new props, or one that changes the type of the color targets, starts no hold where
  all its objects' programs are requested already (`commitScene`, `holdFramesUntilPrepared` without `inFlight`): once
  the props' hold ends, an added object can be missing until they are ready (from reading).
- A projection set by `camera.setState` alone, not by the props, prepares nothing: with illumination on, the first
  frames may lack the trace (read in the code, not seen).

## Plugins on one context

- A plugin disposed on a graphics context it shares leaves the surfaces of the representations still shown in their
  arenas; deleted first, none. A representation is destroyed by the state's `removed` event alone
  (`behavior/static/representation.ts`), not heard once the plugin is disposed.

## Tests

- Six tests fail on Windows' software renderer (`pnpm test:native -- webgpu --software`) and pass on CI's: by its driver
  `webgpu-ladder` (two popping sums, 0.01 over), `webgpu-partial-view` (one pixel for none), `webgpu-image-tiles`' bloom
  (a line of 10 for 8) and `webgpu-motion-blur` (channels off by one); for want of the sphere raster
  `webgpu-level-change`, which counts what it resolves.

## Splats that add light

- A window moved draws the splats again (`_spec/geometry.md` §8): keep the sums of a view at rest, if large volumes ask
  for it.
- A pick through light onto a surface behind it is the surface's, however bright the light.
- The scale of splats read in place (SOG) is 1, not estimated: their scales are not on the CPU.
