# Draft: levels for structures' ball & stick

For GATE 0 of [slice-14](../plan.md). Terse; figures of one run each, 1200×800, WebGPU, installed Chrome, an NVIDIA card of
12 GB, the timing method of `scripts/frame-times.mjs`.

## Measured

ms a frame (three in flight), `close` at 0.3 and `whole` at 2.5 radii:

| structure | atoms | view | spacefill | ball & stick | balls alone | bonds alone |
| --- | --- | --- | --- | --- | --- | --- |
| ribosome (4v6x) | 0.24 M | close | 2.4 | 1.2 | 1.0 | 0.6 |
| | | whole | 0.7 | 1.0 | 0.9 | 0.4 |
| capsid without copies (3j3q) | 2.4 M | close | 0.9 | 1.6 | 1.1 | 0.6 |
| | | whole | 0.9 | 2.1 | 1.2 | 1.6 |
| capsid of 1,680 copies (1m4x) | 16.3 M | close | 1.1 | 2.3 | 1.0 | 1.9 |
| | | whole | 1.9 | **9.5** | 1.4 | 8.5 |

- The ribosome's ball & stick has the bonds between units too (328), the capsids' not (none by default at their size).
- **The sticks are the cost**, and only of a large assembly: at the end by size they are gone from the whole view, what is
  left is about spacefill's time. A ribosome gains nothing.
- **Draw calls**: 3j3q whole 1,390 with sticks and balls, 34 of either's balls; the sticks alone replay 1,362.
- **Making it** (3j3q): 3.8 s till shown, spacefill 0.7 s; the page blocked at most 0.33 s either way (bonds and cylinders
  are made in turns already). Of it about 2.0 s finding bonds, 1.5 s their cylinders. 1m4x: under 0.1 s.
- **Not measured**: WebGL (no sphere raster, no culling on the GPU: the sticks' share is likely larger), memory, phones.

## What the code has

- **Structures' sphere levels are off by default** (`lodPixelSize` 0); the mesoscale preset and Mesoscale Explorer set
  them. Surfaces' and cartoons' levels are on (`lodTolerance` 4). The plan's "on, as for the other kinds" holds for these
  two alone. Spacefill above draws every atom: the sphere raster makes it cheap on WebGPU.
- With `lodPixelSize` set, ball & stick today thins its balls by the chain at its size factor and keeps every stick.
- Balls: `Spheres` reads `lodBalls`, `lodBallsUntil` of its props. Sticks: `Cylinders` draws levels its cell holds, merged
  and culled by member, but no prop reaches the cell (`updateValues`, `MemberPropKeys` lack it; geometry made again keeps
  the old counts).
- **A whole structure's visuals have no levels** (bonds between units, `structure-*`, the default above 10,000 groups of
  units): one instance without a grid is drawn whole (`createIdentityTransform`, `cull`).
- **Without a grid** (`cellSize` 0 or 1) a member is drawn whole at scale 1 at every level: small balls, no sticks.
- Structures of `Size.Huge` and above (30,000 residues) have no bonds between units by default.
- An exporter takes the finest level.

## Proposed

1. **The levels**: with `lodPixelSize` above 0, balls and sticks to `sticksUntil` (1.15 Å a pixel by default, a param of
   ball & stick), then spacefill's at spacefill's size. Of the units' visuals. Both ends from the one prop, computed again
   as props change, no geometry made for it.
2. **Only where both are drawn as such**: the balls and the sticks shown, both impostors, a grid. Else none: sticks alone
   would end in nothing, balls alone or without a grid stay small. The ellipsoid representation shares the bond visuals:
   the param is not theirs.
3. **The least width** as targets' sticks (`lodPixelSize * stickSize` pixels).
4. **The bounds by the largest level's spheres**: the far ones reach past the near ones' padding (culled at the view's
   edge otherwise). To be checked first: whether the cull off the store counts a level's scale.

## Not proposed, and why

- **Fewer cylinders by bond order at mid distance.** The default double and triple bonds are symmetric: no full cylinder
  among them; only an aromatic bond's dashes could go. Their gap is 0.08 Å, under two pixels from 0.04 Å a pixel: an
  ordinary protein's view would lose them. Everything ends at `sticksUntil` instead.
- **One cylinder a bond** (`secondGroup`). It colors the second half alone: marks, picks and layers are the first
  half's. Shader work on both backends for its own slice, if the sticks close up ask for it.
- **Bonds made on demand.** The page blocks 0.33 s at most; it would save 3 of 3.8 s where a capsid opens whole, and makes
  picks and trajectories harder.

## Checks

Picks, marks, clipping, layers of a loci, exports and stubs on both sides of the end; a trajectory's frames; props
changed without a remake; members of unlike counts; each visual alone; no gap at the view's edge; a small structure
unchanged; ball & stick visual cases; WebGL timed before and after.

## Known limits

- An atom and a stick each go by their own distance: a unit at the end shows both kinds.
- A bond cannot be picked or marked past the end; its atoms can.
- Solid spheres hide what sticks let through (a ligand inside, a transparent look).
- A uniform size theme's far spheres are 1 Å: they may not touch.

## Questions (GATE 0), as recommended

1. **On by default** for `Huge` and `Gigantic` structures (30,000 residues), an option for the rest. A ribosome gains
   nothing; ligands, focus views and components are sized by themselves, so stay as they are.
2. **Bond orders**: no step of their own.
3. **Bonds between units**: the same end needs levels for an object without a grid first. Not in Stage 1; off by default
   where levels are on. Where shown they stay drawn at every distance.
4. **On demand**: not in Stage 1; decided once the sticks' memory was measured: left out (the author), an open item of
   graphics' TODO.
5. **WebGL**: yes, by the same cells; timed first.

## Review

Independent, by reading. Held and folded in: whole-structure visuals without levels; the default bond style; the gap's
distance; the cell nobody updates; `secondGroup`'s colors alone; visuals shown singly; bounds; grids. The focus view
needs nothing of its own: its defaults are not sized by a structure.

## Built

Levels by props (`withBallsLevels`), the sticks' end in the cylinders' values, the balls' geometry and grid bounds by
their solid size. Off for all but `Huge` and up.

ms a frame before / after (1200×800, two runs, WebGPU | WebGL2):

| View         | WebGPU            | WebGL2            |
| ------------ | ----------------- | ----------------- |
| 1M4X, whole  | 9.5 / 1.9         | 11.6 / 1.9        |
| 1M4X, close  | 2.3 / 5.0         | 2.4 / 5.0         |
| 3J3Q, whole  | 2.2 to 2.3 / 2.0  | 2.2 / 1.8         |
| 3J3Q, close  | 1.0 to 1.6 / 1.5  | 1.4 / 1.1         |

- **1M4X close up is slower by its sticks' width**: under a pixel before, most of them missed; two pixels now. By
  `sticksUntil` (WebGPU, one run): 1.15 5.0, 0.7 2.5, 0.5 1.7; the whole view 1.7 to 2.1. The default is the author's
  choice: at 1.15 the solid spheres begin at spacefill's second level (few, large), under 1.13 at every atom.
- **Memory** (GPU textures, 3J3Q): 488 MB, balls alone 147: the sticks 340 MB. 1M4X 137 against 103.
- **Review** (independent, code read): three bounds findings, two fixed by the geometry's own bounds
  (`getBoundsSizeFactor`): the CPU cull's grid missed the solid spheres, `sticksUntil` alone left the bounds old. A size
  theme's change alone does not redo the bounds of any sphere geometry: there before, left.
- Not looked at: clip ghosts of a structure's ball & stick with levels, WebXR.

**The author's choice**: sticks until 0.7 and a pixel wide at least for structures, a param of its own
(`stickMinPixels`) in place of the pixel size times the stick's size; targets stay at 1.15 and two pixels. With them 1M4X
takes 2.5 close up and 1.7 whole (WebGPU, two runs). One pixel against two at 0.7: 1.6 / 1.7, 1.0 / 1.1 and 1.2 / 1.5 ms;
finer, chains seen singly; 16, 23 and 10 % against 10, 22 and 7 % of the pixels change clearly in a step of 0.1 Å.

**Targets too, the author's choice**: the same defaults (0.7, a pixel). Ball & stick of packs close up, before / after,
off the store | on it (ms, one run): `isg_mature` 14.4 / 10.5 | 11.5 / 7.3, `MG_1184` 10.4 / 6.6 | 7.4 / 4.8,
`yeast_slab_z600nm` 2.7 / 2.7 | 2.6 / 2.6 (no sticks in view); whole views as before.

**Second review** (the bounds, the width, the defaults), all fixed: a size theme's change left bounds and grid behind
(spacefill's too, before this work: 5.x has it), a size factor changed as the geometry is made again padded by the old
one, a factor by rounding made geometries again (`getBoundsSizeFactor` now, every atom at 1), no test drew a structure's
`stickMinPixels`. At `pixelScale` under 1 a
stick a CSS pixel wide was under a pixel of the target and broke up: at least one of the pass's own now, as lines (the
author's choice). Left: the merge key's least width has no test.

**Third review** (those fixes), all fixed: the bounds' change went by `updateMatrix`, which put exploded units back
(`updateGrid` now, the grid alone, their extra transforms kept); the mesh and complex sphere visuals kept their bounds
as the size theme changed; the pixel limit's test passed with a limit too large. Left: a size factor alone leaves
spacefill's grid as it was (graphics' TODO).

**Fourth review** (those): nothing that blocks. Closed: the bounds kept as a filter let larger atoms in, the grid kept
as the geometry was made again after a size factor. Two older ones to graphics' TODO (moved units put back by
`cellSize`, the bounds of sticks). A size theme's change on 3J3Q (2.4M atoms, WebGPU), before / after: spacefill 70 /
245 ms, ball & stick 851 / 1128 ms, the page blocked at most 68 / 156 and 257 / 430 ms.
