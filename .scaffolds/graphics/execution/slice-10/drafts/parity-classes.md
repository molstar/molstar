# Draft: PARITY, small surfaces drawn by class on the store

Status: approach, reviewed (an independent review against the code); its findings in the steps and risks below.

## What was measured

`yeast_atoms_3x3x3`, one Gaussian layer alone, close (0.6 of the radius from the center, tilted 50°), turning half a
degree a tick, the canvas paused and ticked by hand, a tick waited on (`onSubmittedWorkDone`), temporal multisampling
off (on, a tick draws several samples and the figures compare different numbers of renders: GATE 1's per-tick figures
are of that and too high for the store).

| Layer | Off: ms a tick | On: ms a tick | Off: indexed indirect draws a tick | On |
| --- | --- | --- | --- | --- |
| Gaussian surface | 21.0 | 38.1 | 3,824 | 85,710 |
| spacefill | 14.1 | 18.0 | (other draw kinds) | 39,248 |
| cartoon | 22.5 | 18.6 | (other draw kinds) | 44,439 |

A render of the store's Gaussian surface: its first phase (`renderOpaque`) 17,700 indexed indirect draws, its second
phase (`renderOpaqueSecond`, the occluded copies tested against the frame's depth) 17,700 again: 7 levels of about
2,500 records each, a record a member and level. Off the store a render: about 980 indexed indirect draws (about 310 a
level) and 43 class draws (`drawIndirect`). The CPU's part of a tick is alike (6.5 and 8.2 ms), the canvas size does not
change the cost (70×330 the same), the copies drawn at each level are alike (`readDrawnLevels`). So the cost is the
draws: a draw costs whether it draws anything or not, and nearly all the store's are empty.

## Why

- Off the store (`merged-culler.ts`) small surfaces are drawn by class (`IsoClasses`, `cell-cull.ts`): a segment whose
  surface at a level has at most a class's triangles counts its instances on the class's counter and writes them into
  the class's region (`uTargetBase`); a draw a class and level (`drawIndirect` of the class's triangles, the vertex
  shader's `isoClassSlot`, a surface's triangles past its own count degenerate). Used from `getIsoClassTriangles`
  (`auto`: 512 triangles from 2,000 members on). Only segments with surfaces too large for a class keep a record of
  their own.
- The store's culler (`merged-paged-culler.ts`, kernel `paged-cull.wgsl.ts`) has no classes: a region and a record a
  member and level (`regionOf`: `member * levels + level`), predicted on the CPU by the member's sphere
  (`predictRecords`). A member's sphere is its copies' box: inside a cell every member is in view at every level its
  ranges allow, so nearly every record is predicted, and drawn, in both phases.

A feature off the store the store lacks (the store-parity rule).

## The approach

Port the classes to the store's culler, as off the store:

1. **A stage row's class.** Per stage row (member, level) its class by its surface's triangle count
   (`getIsoClass(count, most)`, `most` by `getIsoClassTriangles(lodLevels.classTriangles ?? 'auto', members)`), -1 for
   none: a count not known yet (a GPU surface's not read back), a raster region, a mesh member, a stage of another
   object. Written into the stage row (`paged-stage-rows.ts`, a word or the flags' bits) where the kernel reads it.
2. **Regions.** Per object, level and class a region after the members' (`uClassBase`), its room by its counts read back
   as the others'. The kernel's `regionOf` maps a visible instance of a row with a class to its class region; the
   workgroup keys stay by (run, level, raster): several keys may share one region's counter, an atomic each as now.
3. **Records.** The args kernel (`paged-cull-args`) writes a class record a level and class (`drawIndirect`: the
   class's triangles times 3 vertices, the region's count, its first slot as the first instance), in both phases'
   blocks. The ghost's and the raster's regions stay without classes.
4. **Draws.** A class list a level (`uIsoClass` in the draw block, as off the store), drawn unindexed; the vertex shader
   finds the instance's surface by its segment as now (`segmentIsoTableBase`, the pose's member word) and its own
   triangle count (`isoDrawn`).
5. **Prediction.** `predictRecords` leaves out a row drawn by class and predicts its class's record where any of its
   rows is predicted; the records compacted at rest (`setListRecords` with the counts read back) as now.

Expected: per render about 310 records a level and some tens of class records, as off the store (the larger surfaces
keep their own); the Gaussian layer close within the PARITY bound. Spacefill and cartoon on the store issue 39–44
thousand draws a tick too, but cost no more than off it (cheap draws of spheres and tubes); not this item's.

## Alternatives considered

- **Tighter prediction** (by tiles or pages instead of the member's box): inside a cell every member has copies near,
  so it rules out little close up, where the cost is.
- **Dropping records empty last frame** while moving: a copy entering the view misses a frame (the author's rule: no
  instance missing for a frame).
- **Multi-draw indirect with a count** (`chromium-experimental-multi-draw-indirect`): not portable, and measured slower
  than the draws of a short run (`render-item.ts`).
- **One class for all**: a draw a level for every member, the largest surface's triangles each: the vertex cost of the
  degenerate triangles; the classes balance it, as off the store.

## Risks

- The kernel's region layout and the second phase's offsets (`regions` from `uRegionCount`, rooms from twice it) grow by
  the class regions; their rooms by counts read back, a class region's room past its instances.
- A store shares one cull across its objects (`parts`): class regions and records per object.
- A row's class changes where its surface is made or its count read back: the layout made again (as `layoutClasses`).
- Tests: a Dawn test that a store's Gaussian layer of many small members issues class draws and draws the same copies
  as without classes (an image the same), on WebGPU (the store culls only on the GPU).

## The review's findings (taken into the approach)

- **Wants** (a blocker as first written): the store asks for a target's finer surfaces by its own records' instance
  counts (`paged.ts` `wants.tell`, from `readWants` of `args`); a member drawn by class has an empty record and its finer
  levels would never be asked for again. So the kernel counts per member and level as well (an atomic a workgroup key
  beside its class region's), and the args kernel writes those counts into the members' records, not drawn.
- **The class limit**: the store's levels carry no `classTriangles` (`paged-surface-levels.ts`, only the resident
  levels pass `lodClassTriangles`): passed through, the same param and default as off the store (128, `auto` 512 from
  2,000 targets).
- **A row's class by its object**: rows are store-wide, each of one object: its class by that object's count, into that
  object's class region.
- **Regions** are the shared cull's: class regions after the ghost's (its base moving with the shape), out of
  `isRaster`'s range, in `layoutBases` (a class region's cap its rows' members) and in the region count that places the
  frame cursor.
- **No copy missing for a frame**: a row moving into a class takes its own wanted room into its class region's when the
  classes are laid out again (else its copies overflow the room until the next read).
- **One class map for all parts**: versioned with the stage rows, every part's records laid out again with it (else a
  member drawn by neither part's lists).
- **Records**: a class branch in the args kernel (4 words, `uClassBase`), in both phases' blocks (`args`,
  `secondArgs`), in the records' template, `setListRecords` and `compactRecords`.
- **Storage buffers**: the store's culled program binds the copy markers and layers too; with the class triangles a
  Gaussian layer may pass the core limit of 8. Counted before building; no classes where it would.
- **Smaller wins on the way**: a level without triangles predicted no record (as off the store); a surface object's
  raster block not predicted.
- **The spec** (`particle-store.md`) already describes classes as the store's own: made true, with the wants rule.

## The open questions, answered

- A row's count is on the CPU (`paged-stage-rows.ts`: `l[2]`): a finer level once read back, the coarsest's upper
  bound before (safe for a class).
- Both phases need class records of their own (the first phase's lists drawn before the second cull runs).
