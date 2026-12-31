# Plan: slice-25 (draft, for the author)

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md); the design is
[drafts/design.md](drafts/design.md).

Work id `slice-25`. **Large packs open faster**: the time to the first picture, and without WebGPU the time to
everything, with no freeze in its place later.

## What earlier works taught this plan

- **What is made as a view nears is timed in the largest pack too**: a load made short moved its cost to the first close
  up more than once. Here it does again ([figures](drafts/figures.md)).
- **No copy missing for a frame**: what is not made yet has something standing in.
- **On and off the page store alike**: the store is WebGPU's, and has its tubes; what is changed here is off it, and D
  is both paths'.
- **Work on demand has one owner**: a list's levels made on demand are there, with turns, order and memory.
  Cartoon meshes join them, no third mechanism beside those and the far stage.
- **A second round of review is a sign of a wrong shape**: no rules for ending a run early, no shape posing as another.

## Done when

- Without WebGPU: `isg_mature` shows its first picture in under 2 s, `MG_1184` in under 3, with everything a whole view
  draws in under 5 (14.8 and 36.4 now).
- Without WebGPU, a jump into `MG_1184` on a page just loaded: a first frame within 1 s, then frames go on, no block
  over 0.5 s but one target's own work (22 s now); everything made no later than on `master` (31.7 s).
- With WebGPU: the slab and the cell show their first picture at least 1 s earlier, everything made at most 0.5 s later
  (four runs a build).
- The same pictures once at rest; exports the same triangles.

## Gate 0

1. **The way**: A (surfaces in turns), B (the two slow parts), C (cartoons: the coarsest at load, finer ones as a view
   nears), in that order. **Recommended**: yes. Seen without WebGPU: up close a cartoon is coarse for a moment.
2. **A cartoon's memory setting** (public): `lodNearMemory`, 256 MB, for cartoons too, only of use without WebGPU.
   **Recommended**: yes, the name and default surfaces have.
3. **D, a pack seen in steps**: its surface first, cartoon and ball & stick after it, WebGPU too. **Recommended**: yes,
   last, and dropped if the end comes more than 0.5 s later.

## Stages and lanes

- **Stage 0**: FIGURES; TRIAL; DRAFT, its review; GATE 0.
- **Stage 1**: TURNS (A); CLOSED and MESHER (B); CARTOON (C); LAYERS (D). A review after C, one after D.
- **Last stage**: LOOK (the author: open and dive into three packs, with and without WebGPU); GATE: last; FINALIZE.

## Testing strategy

The new mesher against the old over random tubes of every kind and grid, the closed test over random meshes, both kept
as tests. The far stage: random changes of view, theme, clip and list between turns, its end compared with one made at
once. Cartoons: every copy drawn at every frame of a jump; an export before and after. Pictures on both backends at
rest. Opening and jumps timed as in the figures.

## Known risks

- Merged objects built again for each turn that draws something: with more turns more of it (a block of its own).
- The list's levels are written for the GPU's surfaces in places (grids by resolution, a far octahedron): what differs
  goes into one place, not a test at each.
- Structures' cartoons on WebGL share the mesher: their pictures are in the visual suite.

## Out of scope

The page store's loading; packs with templates; the many small savings with WebGPU (to the TODO); the file format.
