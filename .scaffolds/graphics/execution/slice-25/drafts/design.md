# Draft: large packs open faster

Of the figures ([figures.md](figures.md)) three things follow: without WebGPU nearly all of a load is cartoon meshes no
whole view draws; made only once near, they would freeze a jump close up, where surfaces do so today; with WebGPU no one
part is slow, but nothing is shown until the last layer is made. Reviewed once; what changed by it is at the end.

## A. The CPU's surfaces made in turns

`makeFar` (`representation-far.ts`) takes the wanted targets in the order told and makes each without a pause: the 22 s
freeze close up, and a block of 1.6 s as `MG_1184` opens.

- **A turn is a task of its own**: it makes targets for about 30 ms (`TargetBatchTimes.turnMs`), one at least, draws
  what it made and ends; what is left is the next task's. Why not pauses inside one long task: the list's updates wait
  in the same queue (`serialize`), a changed theme, clip or region among them, and copies that come near meanwhile would
  be drawn by nothing. Between tasks they take their turn, with no rule for ending early.
- **Nearest first**, by the distance a target was told at (`MergedWants.want` passes it, the far stage drops it). It is
  exact only past the finest level's range; within that, in any order.
- **What no view has asked for in a while is dropped** (`LevelsOnDemandTimes.letGoCooldownMs`, the list's levels' rule),
  not at once: an image's wants and the canvas's differ.
- **An image waits while something is being made**: its limit of 10 s (`image.ts`) counts from the last thing made, not
  from the start. Why: one block of 22 s always beat that limit, turns would not.

## B. The two slow parts

- **`isMeshClosed`** by typed arrays, lists of edges by their lower vertex: the same answer for every mesh, an edge from
  a vertex to itself and edges of three triangles too.
- **`createTubeMesh`** by typed arrays: a ring's frame once, no small arrays, only vertices a triangle uses. Expected 4
  to 6 times as fast (an estimate). Computed in 64 bit and rounded as written, rings in the order they have: the same
  triangles, compared by corner. Exports and structures' cartoons on WebGL gain too.
- The density and marching cubes stay: in turns no longer a freeze.

## C. Cartoon meshes by the far stage

As built. The draft had them as levels made on demand (`createLevelsOnDemand`), each grid a visual of its own. Dropped
as A was built: a level's object is merged again whole each time one more of its meshes is made, and with meshes made on
the CPU that was the cost A had to cut (a merge a surface made it finish later than `master`). The CPU's surfaces' stage
(`representation-far.ts`) has the turns, the order, the groups of limited size, the memory and the near copies already.

- **At load the coarsest grid alone** (one along a residue, two around), of every target, in the octahedron's place: it
  stands in for finer ones till they are made. Finer ones as a view wants them, in one mesh from the wanted grid on
  (`TargetNearLevel`).
- **What is seen meanwhile is the coarse cartoon**, off by 2.1 Å at most. At the preset's tolerance (8 pixels) that
  grid is the one wanted from about 255 Å on, the layer ends at 300: at its hand-over nothing is missing or changes. The
  next is wanted from about 96 to 255 Å, the finest nearer.
- **Made a quarter ahead** (`CartoonMakeAhead` 1.25; a surface's 2): its grids are 2.7 times apart in distance.
- **With a backend alone, and more grids than one**: with no canvas no view would ask for the finer ones.
- **Its memory**: `lodNearMemory`, which the CPU's surfaces have, for a cartoon drawn as a mesh.
- **A near cartoon is of all its target's copies**, not of the region near the view as a surface is: a jump finds none
  missing, and an export has nothing to make again (the review's finding).
- **An export makes the finest grid of every target first** (`MergedWants.holdFinest`), and leaves out a far object its
  near one draws (`finestValues`): three packs export the same triangles and copies as before.
- **Without levels** (`lodTolerance` 0) every target's finest at load, as before.

## D. The surface shown before the rest is made (last)

`setParticleLayers` commits once for all layers. The first time a list is shown so, and then alone, the layer the
caller names is committed first (`showParticleDetail`: the surface), the others after it.

- **Never for layers that are there already**: their bands meet only if set together, a gap between them else.
- **Each cell is tagged with its layer's index**, and found by that: the tree's order is then the order they were made
  in. Without it a second call would take the surface's cell for ball & stick's.
- **Two updates**, as a list's layers and its particles without a target are already: a transaction would make them one
  stretch for who listens (`isUpdating`), but takes all layers back where one fails.
- It gains 1.5 s of the slab's 5.4 and 1.9 s of the cell's 7.7, the end 0.23 and 0.36 s later: kept (0.5 at most).

## Not proposed

- **An octahedron as a cartoon's stand-in** (trial 1): a surface's shape and colors where a ribbon is due, its own rules
  for exports, levels and what is drawn past its start.
- **Tubes drawn by WebGL2's own shaders**: no mesh at all, but some 400 lines of vertex stage and the merged tubes'
  patterns again in GLSL, none of it on WebGL1. A slice of its own, if close ups are still too slow after C.
- **The CPU's surfaces as levels on demand too**, the far stage gone: fewer mechanisms, a larger change than this needs.
  To the TODO.
- **Making meshes in workers**: the package has none.
- **Many small savings with WebGPU** (the slab's list): each 0.1 to 0.4 s of 5.5; to the TODO with their figures.

## Order

A, B, C, D. A and B each stand alone; C is quick to load without A, but B makes it so; D last.

## What the review changed

Thirteen findings. Pauses inside one task became tasks of their own (A). The octahedron as a cartoon's stand-in became
the coarsest grid (C), which answers four findings at once. Images' limit, exports, D
for the first show alone and by tags, and the targets of the plan are new. For the TODO, older and not of this work: a
host that holds the levels does not hold the CPU's surfaces (`setLevelsHeld`); a changed quality makes all made surfaces
again without a pause.

## What the review of A to C changed

Twelve findings, eleven held. Most had one cause: "made, not drawn yet" was a state that other updates did not know of.

- **An update of the list settles it** (`endUpdate`, `beginUpdate`, `updateClip`): a list with templates vanished,
  targets were drawn twice, a moved clip cut some at the old place, an export held amid an update missed targets.
- **Letting go is a task of the list's queue**: amid an update it left targets drawn twice for good.
- **Nothing is dropped while one waits** (`whenFarMade`): an image beside a canvas gave up with 59 of 200 at the finest.
- **Cartoons near of all their copies**, and a target that fails fails alone.
- Older, to the TODO: a list's CPU surfaces miss copies for a moment after a jump, are of all copies after an update,
  and are exported twice where their near copies are a part.

## What the review of that, and of D, changed

Seven findings, all shown by a run; six fixed, each with a test that fails without it.

- **An update that fails midway** left the targets known only up to the failure, so the next letting go took every near
  copy away. An update's targets are now found apart (`farNext`) and taken over at its end.
- **Letting go lost**: a still view stayed over the memory after two waits in a row; "let all go" was dropped while
  another letting go was queued.
- **An export given up** went on making every cartoon while its wait lived.
- **D's two commits** opened a gap: set again meanwhile, a list had a layer twice and the older setting; a first layer
  that failed was tried twice. Calls for one list now take turns, and the first one's cell is kept, failed or not.
- Not fixed: layers of a state saved before the layers were tagged by index are made anew, not updated in place. Only
  unreleased versions saved such states.

## Beside slice-23 (the cartoon from control points)

It landed first (`3dba5e73c`), so this was merged on it. It changes the same mesher, `tube-mesh.ts`, in what it draws.

- Two files conflicted. `tube-mesh.ts`: its shapes, by this mesher's way of building. `target/cartoon.ts`: imports
  alone.
- A side's triangle is flat by the grid alone there (two around, or four but of a sphere), no longer by its normals: the
  flat ones are written at once, and nothing is kept a triangle of how it is shaded.
- Held by corner against its mesher: no triangle apart, in order, over random points of every code (11,200 tubes
  at five levels each, up to 1e-7) and the packs' own traces (exactly). Points of height 0 beside a cap alone differ:
  both divide by a floor there and draw a tube of a million Angstrom, by their rounding.
- Its test of a ring of two residues held that the tube has vertices; none of them was of a triangle. The test says so
  now.
- The Struct* viewer's single file stays in its budget (11,674,544 of 11,680,000 B).
