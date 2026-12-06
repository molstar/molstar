# Plan: The molecular surface's field in a sparse band of bricks

## Status

- **In progress**: steps 1–7 done: the representation's WebGPU surface is computed in the band's bricks, without a
  dense texture or dense buffers (7qpd at 0.25 Å: 2.5 GB → about 400 MiB); step 6: no field waits for a readback; step
  7: the CPU SES in bricks too (836 → 178 MiB). Next the Gaussian surface (step 8, measured, deferred). Follows
  [gpu-molecular-surface.md](gpu-molecular-surface.md); the `bricks` input and the marking are kept generic.
  `computeMolecularSurfaceField` without `bricks` keeps the dense field (the Dawn tests' reference).

## Why

The compute path keeps dense per-cell storage of the field's whole box: the field texture (rgba fp16, 8 B), the
scatter's `sas`, `dist` and `owner` (12 B) and the marching cubes' `pointBases` (4 B), 24 B a cell. The marching cubes
read only cells near the level, and the exact field is computed only within a tube about it.

Measured on 7qpd (11.5 k atoms, `r_p = 1.4`, Bondi radii; the bricks within two cells of a point with a crossed edge,
an upper bound on what is needed, see Marking):

| Resolution | Dense grid            | 4³ bricks kept | 8³ bricks kept | 16³ bricks kept |
| ---------- | --------------------- | -------------- | -------------- | --------------- |
| 1          | 1.9 M cells, 44 MiB   | 27 %           | 36 %           | 52 %            |
| 0.5        | 14.9 M cells, 341 MiB | 19 %           | 24 %           | 33 %            |
| 0.25       | 117 M cells, 2.7 GiB  | 11 %           | 16 %           | 22 %            |

With 8³ bricks at 16 B a kept cell (decision 3): 0.5 Å from 341 to about 55 MiB, 0.25 Å from 2.7 GiB to about
290 MiB. The share falls as the resolution rises (the band is a shell of a few cells: area over volume). Besides
memory: the clears, the write and the marching cubes' count pass run over the kept cells only, and the fallbacks for a
grid beyond a 3d texture's side or a storage buffer (`getMolecularSurfaceGpuFallbackReason`) become a limit on the
kept cells.

## Design

- **Bricks**: the grid split into `B³` cells (`B = 8`, decision 1). A **brick table**, one u32 per brick of the
  coarse grid (`⌈dim / B⌉`: 7qpd at 0.25 Å 236 k entries, under 1 MiB), holds the brick's slot plus one or 0 (not
  kept). An **active list** holds each kept brick's coordinate by slot, for indirect dispatches. A cell's storage index
  is `slot · B³ + local index`.
- **Marking** (which bricks are kept), after the circles and before the field, at brick granularity:
  - The marching cubes read the values at the corners of crossed edges (within `h` of the level, the distance being
    1-Lipschitz) and their central differences (one cell more): every read point has `|d − r_p| ≤ 2h`, the window the
    `tube` already follows. So a brick is kept when it may hold a point with `d ∈ [r_p − 2h, r_p + 2h]`.
  - The field is the least distance over the candidates (exposed faces, arcs, points). At a point in the window, the
    candidate that attains the least has its own distance in the window, so marking for each candidate the bricks where
    its distance range meets the window keeps every brick needed; other candidates' marks only add bricks.
  - A candidate's range over a test box (`S³` cells, `S` dividing `B`, decision 1): its distance at the box's centre
    ± half the box's diagonal `δ` (the distance being 1-Lipschitz), and none where the box lies outside the region the
    candidate can be nearest in, by more than `δ` (QS): an arc's cylinder `ρ ≤ r_c` between its atoms' planes and its
    exposed span (beyond it, the distance to the nearer end); a point's cone from it through its three atoms (three
    planes). A face is `R_i − |x − c_i|` over its whole sphere, and reaches `max(0, 2h − r_p)` beyond it: where
    `2h > r_p` the window holds negative values, outside the SAS, which the atom pass's signed distance writes.
  - Kernels `ses-mark-atoms` (exposed atoms only: the buried have no face), `ses-mark-arcs`, `ses-mark-points`, a
    thread per candidate over its test boxes, a flag per brick set (a plain store of 1).
  - Slots by a prefix sum over the flags (`getPrefixSum`), the active list written with them.
- **The field into the bricks**: `ses-atoms`, `ses-arcs`, `ses-points` and `ses-write` address cells through the brick
  table and skip cells of bricks not kept; the clears cover the kept bricks' cells. The values in a kept brick outside
  the tube are clamped as now.
- **The marching cubes on bricks**: an input kind `bricks` of `extractArenaIsosurface` beside `buffer` and `texture`:
  the brick table, the active list and the values (the field and the packed group per cell). The count and emit passes
  dispatched indirectly over the kept bricks (`B³ = 512` cells, two workgroups of 256 or a loop); `pointBases` by slot
  (`slot · B³`); a read of a neighbouring cell (edges, cube corners, normals, the vertex an edge's lower point owns)
  through the table. By the window, every cell read is in a kept brick; a read outside one (a bug) reads as outside.
- **Capacity**: the kept bricks' count is known on the GPU only, and not read back before the field goes on. A field
  reserves slots from the per-key needs (`lastNeeds` gains bricks per atom, a tenth more), a first one from an estimate
  (decision 2); the slots kernel keeps the marked bricks up to them, `ses-brick-args` writes the kept count and the
  indirect dispatch of the write and the marching cubes. The count of all marked is read back afterwards
  (`MolecularSurfaceBricks.complete`): it records the needs, and a field short of slots is extracted again
  (`ArenaExtractionCount.inputIncomplete`, as a surface short of vertex pages).

## Decisions

1. **Brick size `B` and test box `S`** (measured in step 1). Kept share of the box, 7qpd at 1 / 0.5 / 0.25 Å:

   | Bricks | Ideal              | `S = B`            | `S = 4`            | `S = 2`            |
   | ------ | ------------------ | ------------------ | ------------------ | ------------------ |
   | 8³     | 32 / 22 / 14 %     | 39.5 / 27.7 / 21 % | 37 / 25.7 / 20 %   | 34 / 23.6 / 18.6 % |
   | 4³     | 23.6 / 15.6 / 8.8 % | 27.6 / 20.6 / 17 % | 27.6 / 20.6 / 17 % | 25 / 18.8 / 15.5 % |

   1cbs (more surface for its volume) keeps more: 8³ with `S = 2` 55 / 35 / 25 %.

   The tests (each candidate over its test boxes; the boxes overlap many candidates), 7qpd at 1 / 0.5 / 0.25 Å, against
   the grid's 1.9 / 14.9 / 117 M cells: `S = 8` 0.7 / 1.5 / 5.2 M, `S = 4` 1.2 / 3.9 / 21 M, `S = 2` 3.5 / 16.5 /
   120 M (as many as the cells). The CPU helper's times (unoptimized, against the CPU field's 0.8 / 1.1 / 3.7 s): 0.36 /
   0.5 / 1.4 s, 0.43 / 1.4 / 5.8 s, 1.1 / 4.7 / 31 s.

   **Proposed: 8³ bricks, `S = 4` tests**: `S = 2` keeps 1–2 points less of the box for 5–6 times the tests; 4³ bricks
   keep a sixth less again, for 8 times the table and its lookups in every neighbour read of the marching cubes. Later,
   if the marks' share matters more: boxes refined only where a coarser box passed (`S = 8`, then 4, then 2).
2. **The first field of a key**, with no needs yet:
   - **A**: mark, read the count back, then reserve and compute (one wait more, the first time only).
   - **B**: an estimate, the field extracted again when short.
   - **Taken: B**, no field waits for the count: `BricksPerAtomResolutionSq` 0.3 (measured 0.12–0.25 on 7qpd, 0.17
     on 1cbs: the kept bricks per atom scale as `1 / resolution²`) plus 64. On 7qpd it reserved 3521 / 13890 / 55365
     slots for 1349 / 7460 / 45520 marked at 1 / 0.5 / 0.25 Å, none short.
3. **Values in place.** `ses-brick-write` turns `dist` into the field value (f32 bits) and writes the group after the
   values in the same buffer (`dist` twice as long with bricks); with the brick meta (counts, table, active list in
   one buffer) the marching cubes bind two input buffers, so their emit kernel stays at the core's 8 storage buffers
   (five separate ones were 11). 20 B a kept cell (with `sas`, `owner` and `pointBases`) instead of 24 B a cell of the
   box, no field texture. **Taken**: the shared 3d texture of `molecular-surface-mesh.ts` is gone.

## Steps

1. **Marking measured on the CPU**: done (a test helper over the CPU field's candidates, not shipped). Against the ideal
   set (bricks with a cell in the window, from the exact field) on 1cbs and 7qpd at 1, 0.5 and 0.25 Å: no needed brick
   missed in any setting. The whole circles and spheres kept 1.3–2.1 times the ideal; the test boxes alone hardly
   helped, nor did an arc's span or a face's buried cap: the excess was the solvent side of the points' spheres and
   the arcs' tori. Their regions (QS) and `S = 2` keep 1.05–1.33 times the ideal on 7qpd, 1.05–1.5 on 1cbs (decision
   1). A face's reach beyond its sphere at coarse resolution was found by a missed brick.
2. **Marking and slots on the GPU**: done (`computeMolecularSurfaceField`'s `bricks` option, not yet used by the
   visual). `ses-circles` flags each atom (a circle, an exposed arc); `ses-mark-atoms`, `ses-mark-arcs`,
   `ses-mark-points` a thread per candidate and column of test boxes; slots by the prefix sum and `ses-brick-slots`
   (the table and the active list). Dawn tests against the dense field of the same run (the ideal bricks from its
   `sas` and `dist`): none missed, the table and list consistent, kept over needed 1.25 (1cbs at 0.5 Å, as the CPU
   helper), 1.2–1.6 on clusters, 2.1 for a 3 Å probe (overlapping probes: a point's cone holds cells another probe is
   nearer to). The pass on 7qpd (Chrome, RTX 4070 Ti): 0.05 / 0.09 / 0.24 ms at 1 / 0.5 / 0.25 Å, of a field of 4.4 /
   8.8 / 37 ms; `S = 2` would cost about a millisecond more at 0.25 Å for 7 % fewer bricks.
3. **The field into bricks**: done for the scatter (`dBricks`: `ses-atoms`, `ses-arcs`, `ses-points` address cells by
   `cellSlot`, cells of bricks not kept skipped). With `bricks` the atom pass runs after the marking, `sas`, `dist` and
   `owner` hold the kept cells only, and the kept count is read back first (one wait more, until step 5's needs); no
   dense write (step 4 writes in place). Dawn tests: every kept cell's values the dense field's (the SAS distance bitwise, the field within 1e-5 Å: with coincident atoms a point is found from either twin, the neighbour lists' order varying between runs), the owners but at ties
   (under 1 %). Measured on 7qpd (GPU): the field 8.8 → 8.4 ms at 0.5 Å, 37 → 31.7 ms at 0.25 Å, the gain the dense
   write and clears; the scatter passes the same (skipping a whole brick in the column loops gained nothing: the
   kept cells' work dominates). The atom pass is the largest (10 ms at 0.25 Å, its faces' occlusion tests against
   30–60 neighbours): open, apart from the bricks.
4. **The marching cubes' `bricks` input**: done. `ses-brick-write` writes each kept cell's field (f32, into `dist`) and
   group plus one (into `owner`) in place; the `bricks` input of `extractArenaIsosurface` (`dInput_bricks`) runs 8
   workgroups of 4³ a kept brick (`gridPoint` through the active list), `pointBases` by slot, a point read through the
   table; an edge to a point not kept is not crossed and a cell with such a corner has no surface (the window holds
   every point either reads). Dawn tests: the triangles of the bricks those of a dense grid of the same values (the
   bricks' where kept, the dense field's elsewhere) on 1cbs and the clusters, a group for every vertex. Measured on
   7qpd (GPU, the same triangles): the marching cubes 0.79 → 0.59 ms at 0.5 Å, 5.8 → 3.1 ms at 0.25 Å; field and
   marching cubes 37 → 32.6 and 5.8 → 3.1 ms at 0.25 Å. The frame's wall time 54 → 48 ms at 0.25 Å, but 15 → 21 and
   19 → 21 ms at 1 and 0.5 Å: the kept count's readback, until step 5.
5. **The visual on it**: done. `createComputeMolecularSurface` computes the field with `bricks` and extracts the
   `bricks` input, without a texture; the fallback reasons without the 3d texture's side (the band's estimated cells
   against a storage buffer instead). Tests: Dawn (a field short of slots reports it and keeps all with the count it
   recorded; the visual's surface against the CPU's), visual cases unchanged, the benchmark's GPU path as the
   representation's. Measured on 7qpd (Chrome, RTX 4070 Ti, the same triangles): the frame 15.4 → 12.9 ms at 1 Å,
   18.5 → 18.2 ms at 0.5 Å (as dense: the brick count is no longer waited for); a trajectory frame (10 k atom globule,
   0.5 Å) 23.2 → 21.7 ms. The field's GPU storage (`sas`, `dist`, `owner`, `pointBases`) 41 / 319 / 2508 MiB dense,
   12 / 65 / 392 MiB in bricks after the first field (28 / 109 / 433 MiB with the estimate), at 1 / 0.5 / 0.25 Å.
6. **The circles' counts on the GPU**: done. The field reads nothing back before its commands are recorded: the
   lists', circles', arcs', points' and bricks' capacities from the needs of its key (else estimates: 64 neighbour
   entries, 4 arcs and 4 points an atom, the circle kernel of 128), `ses-candidate-args` writes the indirect dispatches
   of the arcs' and points' kernels and marks from the circles' counters, which those kernels read their count from
   (`candidateCount`). One read afterwards (`MolecularSurfaceFieldCheck`: the counters, the neighbour total, the
   bricks) records the needs and tells a field short of a capacity, extracted again (the visual) or run again (the
   tests). Dawn tests: a 3 Å probe's first field reports its circle kernel short, the next runs complete. Measured
   (Chrome, RTX 4070 Ti, the same triangles): 1cbs 11.7 → 8.4 ms at 1 Å, 10.7 → 8.3 ms at 0.5 Å; 7qpd about the same
   (13–14 and 17.8 ms); a trajectory frame (10 k atom globule, 0.5 Å) 21.7 → 17.6 ms.

7. **The CPU SES**: done (WebGL's path, small units and the GPU's fallback on WebGPU). It kept 8 B a cell of the whole
   box (the field and the group), 836 MiB at 7qpd 0.25 Å, and the CPU marching cubes scanned every cell.
   `calcMolecularSurface`'s `bricks` option marks after the circles as the GPU does (4³ test boxes, each candidate's
   region, a column's z cut to its ball or slab) and keeps only those bricks (`FieldBricks` in core: an offset per brick,
   a kept brick's cells contiguous); the passes write a row's z in runs within a brick, through the table (dense: one
   run a row, the grid's own layout; runs of 8 there cost 10 %). The marching cubes' `bricks` param visits the rows'
   runs through kept bricks, a cell with a corner outside them having no surface (the GPU's rule). Measured on 7qpd
   (Node, r_p 1.4): kept 1.11 / 1.17 / 1.43 times the ideal at 1 / 0.5 / 0.25 Å, none missed (also at r_p 0, 0.3, 3, 6:
   1.03–2.5 times); memory 14 → 5, 106 → 29, 836 → 178 MiB; the field about as fast (the marking 45 / 70 / 150 ms, a few
   %), the marching cubes 22 → 31, 140 → 144, 1061 → 647 ms (their reads through the table at coarse resolution); the
   same field in the kept bricks, the same mesh. The mesh and wireframe visuals use it unless floodfilled (`floodfill`
   walks the whole field); the GPU's fallback uploads the bricks as they are (no dense scan). WebGL's atlas marching
   cubes (not the SES's path) and other readers keep the dense field.
8. **The Gaussian surface on WebGPU**: its density in an rgba fp16 3d texture of the whole box, then the same compute
   marching cubes (the `bricks` input as is). Marking by intervals: an atom's contribution falls with distance, so its
   least and greatest over a brick (grown by the cells the normals read) come from the brick's nearest and farthest
   point; their sums bound the brick's density, and a brick is kept when the bound holds the iso level. The interior
   (above the level) drops out, and with it most of the splatting. Measure first: the kept share at 4³ and 8³ bricks
   at its default resolution, which is coarser (wider intervals per brick).
   - Measured (a CPU helper, smoothness 1.5, vdW radii): over a whole brick every atom's least contribution is 0 (its
     cutoff `2r` about 3.4 Å, a brick 8 Å at 1 Å), so the intervals are taken over test boxes of `S` cells and a box's
     marked bricks are those within 2 cells of it. A box holds the points `[S·i, S·i + S]`, one more than its own: an
     edge across two boxes, each wholly on one side of the level, lost its crossing (bricks missed until then). No
     brick missed since. Kept share of the box against the ideal (bricks within 2 cells of a crossed point):

     | Structure, resolution | Ideal 8³ | 8³, `S = 2` | 8³, `S = 4` | Ideal 4³ | 4³, `S = 2` |
     | --------------------- | -------- | ----------- | ----------- | -------- | ----------- |
     | 7qpd, 1 Å             | 41 %     | 46 %        | 50 %        | 32 %     | 37 %        |
     | 7qpd, 0.5 Å           | 28 %     | 31 %        | 33 %        | 23 %     | 26 %        |
     | 1cbs, 1 Å             | 76 %     | 91 %        | 98 %        | 55 %     | 68 %        |
     | 1cbs, 0.5 Å           | 50 %     | 57 %        | 61 %        | 39 %     | 46 %        |

   - Less than the SES keeps away (its band is a few cells at any resolution; the Gaussian's is wider at its coarser
     default): about half the memory at 1 Å on a protein, a third at 0.5 Å, nothing on a small one. Little time to
     gain: its GPU work is already small (`pnpm benchmark --filter 'mc/gaussian/*'`, Chrome, RTX 4070 Ti: density and
     marching cubes 0.25 ms for 7qpd at 1 Å, 2.1 ms at 0.5 Å, 6.1 ms for a 100 k atom globule at 0.5 Å; the frames 7–20
     ms, mostly CPU), and skipped cells saved nothing for the SES. So memory alone, for very large structures or fine
     resolutions: not started; decided by the user.

## Not in scope

The vertex arena (already paged) and other volumes' isosurfaces (no candidates or bounds to mark from).
