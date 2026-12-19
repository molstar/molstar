# Plan: Molecular surfaces on the GPU (exact SES, molecular skin)

## Status

- **In progress**: step 0's exact SES on the CPU done (decision 3B): `calcMolecularSurface` computes the exact field,
  the sampled circle pass and `probePositions` removed (`breaking-v6-changes.md`). Step 1 done: the field with compute
  kernels (`gl/compute/molecular-surface.ts`, `computeMolecularSurfaceField`), the CPU field's to f32 on a Dawn test.
  Step 2 done: the representation draws it (see Step 2 as built). The neighbour lists on the GPU too (decision 5, step
  5). Steps 4 (the CPU/GPU cutoff) and 5 (trajectories, many units) done. The skin (step 3) is postponed. Other decisions below marked **Proposed**; the steps' order follows them.
- **Step 2 as built**:
  - `MolecularSurfaceVisual` and `StructureMolecularSurfaceVisual` (`selectVisual`): the texture mesh of the compute
    path (`MolecularSurfaceTextureMeshVisual`, the field in the band's bricks, the compute marching cubes on them at 0
    into the vertex arena: [sparse-band-grid.md](sparse-band-grid.md)) or the CPU mesh. `tryUseGpu` (default on), wireframe on the CPU.
  - On the CPU (logged, `getMolecularSurfaceGpuFallbackReason`): `tryUseGpu` off; no compute kernels (WebGL,
    decision 4A), or a device whose storage buffers a stage are fewer than the kernels bind (checked with their
    schemas); `includeParent`; `floodfill`; a band (8 B a cell) or neighbour lists (the first estimates, a margin of
    1.5) beyond a storage buffer; fewer than `40 × resolution²` atoms, at most 100 (a single atom always).
  - What the GPU field finds it can't compute (`ok: false`: its lists, arcs or points beyond a storage buffer, a circle
    of more gaps than the kernel's segments, a band beyond a storage buffer; the last two from the last field of the
    visual, until the probe or the resolution changes) the visual computes on the CPU, banded (the CPU field's own
    bricks, marked as the GPU marks them), and uploads into the same bricks (`getCpuFieldBricks`: each brick's cells
    reordered), drawn by the same marching cubes: a texture mesh still. The CPU field outside the fields'
    queue (seconds: the other surfaces go on), once a geometry, on the update's task context for a first extraction and
    on its own for an extraction again (the update's task has finished). Where its band is beyond a storage buffer
    too, the surface is reported and drawn by the CPU mesh visual (`getGpuFallbackReason`, keyed by the model's
    hierarchy, the unit and the probe and resolution, at its element count or more): an extraction again keeps the
    surface it drew until the next update, a first draws none and its representation recreates the visual as the CPU's
    right after (`selectVisual`'s choice checked again once an update settles or fails).
  - The needs keyed by the visual (an object kept in its geometry's meta, across its updates and a trajectory's
    frames): a unit's invariant id restarts with every structure, so two structures shared and overwrote them.
  - An extraction again checks after the fields queued before it that its surface is still the mesh's latest
    (`IsosurfaceTarget.isCurrent`), else skips and returns its pages; a new extraction registers on the mesh it
    updates before it awaits anything, so an older one is stale from then on.
  - `computeMolecularSurfaceField` records its commands synchronously (nothing awaited), so its `GraphicsTimer` group
    closes before the extraction awaits: a group open across an await takes in the groups others open meanwhile.
  - One field at a time per context (`runMolecularSurfaceExclusive`), its isosurface's commands recorded before the
    next field clears the shared buffers.
  - The atoms and grid are the CPU field's (`get*MolecularSurfaceComputeInput`): the same cells, the same triangles.
  - Tests: Dawn (the fallback reasons, the GPU surface's triangles against the CPU's within 1 %, a group for every
    vertex, per unit a large chain on the GPU and small ones on the CPU; the field against the CPU's on 1cbs, medium);
    visual cases `molecular-surface-cpu`, `molecular-surface-gpu`, `molecular-surface-gpu-smooth-colors` (WebGPU's GPU
    surface against WebGL2's CPU one, within 1 % of the pixels: the GPU surface's bounding sphere is the conservative
    one of the atoms, the CPU mesh's the tight one of its vertices, so the fitted cameras differ by a third of a
    pixel). The merged visual cases keep the CPU (`tryUseGpu: false`): texture meshes do not merge.
  - **Measured** (`pnpm benchmark --filter 'mc/molecular-surface/*'`, Chrome on an RTX 4070 Ti, field and marching
    cubes, medians; the triangles equal on both paths in every case):

    | Case                   | CPU     | WebGPU  |
    | ---------------------- | ------- | ------- |
    | 1cbs, res 1 / 0.5      | 87 / 123 ms | 10 / 10 ms |
    | globule 10k, res 1 / 0.5 | 758 / 913 ms | 34 / 38 ms |
    | 7qpd, res 1 / 0.5      | 746 / 1214 ms | 17 / 21 ms |

    With the exact values to two cells (the normals' stencil, see the CPU section), the neighbour lists on the GPU,
    and the CPU's circles first (see the CPU section). Before: the CPU 155 / 206, 1319 / 1575, 1148 / 2026 ms (40 %
    more than with one cell, before the normals were fixed: 92 / 135, 946 / 1175, 794 / 1450 ms); WebGPU with the
    lists on the CPU 14 / 19, 65 / 68, 59 / 75 ms.

  - **The cutoff** (`mc/molecular-surface-cutoff/*`, resolutions 0.5 to 8, the qualities'): the GPU path costs about
    4 ms at any size (dispatches, one readback, the isosurface), the CPU grows with the atoms and much less with the
    cells (its circles and vertices per atom whatever the grid); they cross near 15 atoms at resolution 0.5, 40 at 1
    and 1.3, 100 at 3 and 8: `40 × resolution²`, at most 100. Not capped, the lowest quality's resolution 8 kept
    chains of 1.7 k atoms on the CPU (3j3q at auto quality: a minute, against 2 s at low quality on the GPU). Off for
    the units of a structure of 32 to 10 k symmetry groups, batched (`isBatchedSurfaceScale`,
    [merged-arena-surfaces.md](merged-arena-surfaces.md) step 9).
- **Step 1 as built** (it departs from the pipeline section below, which is the first design):
  - **Scatter, not gather**: as the CPU field, each primitive writes the cells near it (a thread per primitive and
    column of its box), the least value per cell by `atomicMax` on keys that order the values (a cleared buffer holds
    none). No binning of arcs and points into the cell grid. Kernels: `ses-atoms` (the SAS distance and the faces),
    `ses-circles` (a thread per neighbour pair: the covered intervals, the arcs and points appended by atomic
    counters), `ses-arcs`, `ses-points`, then the same kernels again for the owner of each cell (where its value is
    theirs: the SAS distance's first, then the field's), and `ses-write` into the rgba fp16 texture (`d − r_p`, the
    surface at 0; the group packed in rgb).
  - **Neighbour lists on the GPU** (first on the CPU with `GridLookup3D`, 32 ms of 7qpd's field): the atoms sorted
    by a coarse grid of cells of twice the largest SAS radius (`ses-bin` counts per cell with atomics, a prefix sum,
    `ses-scatter`), each atom's neighbours from the 27 cells around it counted (`ses-neighbour-count`, the most too),
    offset (a prefix sum of `n + 1` counts: the total last) and written with each entry's atom (`ses-neighbour-fill`);
    `ses-circles` runs a thread per entry. Two kernels for count and fill: one would bind nine storage buffers, the
    core limit is eight.
  - **A circle's intervals folded into their union as they come** (`fold`): segments sorted by start, the entries
    whose intervals start and end each, an exposed arc from a segment's end to the next one's start; the circle is
    buried as soon as the union covers it all round, the rest of the neighbourhood not visited. No limit on a circle's
    neighbours (the segments hold its gaps, 32), so no probe radius limit. It replaced the arrays of all of a circle's
    neighbours (sized by a define up to 1024, then the CPU above 6 Å) and their sort. A circle meets about 0.6 of an
    atom's neighbours: on 7qpd at most 44 / 66 at 1.4 Å, 207 / 334 at 4 Å, 469 at 6 Å, with a hydrogen per heavy atom
    883 at 6 Å. Measured (7qpd, 1 Å, the circle pass): 1.4 Å 1.7 → 1.3 ms, 5 Å 852 ms (insertion sort) → 246 ms
    (shell sort) → 22 ms; folding every 2, 4, 8, 16 intervals 28, 38, 57, 101 ms. The default cases' frames faster too
    (7qpd 13.2 → 9.0 ms at 1 Å, 17.8 → 13.0 ms at 0.5 Å; a trajectory frame 17.6 → 13.6 ms), the same triangles. 1aon
    settles in 0.24 s at 3 Å, 0.29 s at 5 Å (7.6 s before the needs' rescaling and the union), 1 s at 8 Å, 2 s at
    10 Å.
  - **No readback before the field's commands** ([sparse-band-grid.md](sparse-band-grid.md) step 6): the capacities
    from the needs of the field's key, else estimates (the lists' scaled by the cube of the mean SAS radius); a field
    short of one is computed again. A short capacity cuts off what comes after it, so the needs after one are scaled
    by how short it was (else each run found the next one short: 7qpd at 3–4 Å took more runs than a surface is
    extracted).
  - **Needs across a change of probe or resolution**: kept with the mean SAS radius and the resolution they were
    measured at and rescaled to the next field's (neighbours and a circle's hits by the cube of the radius, arcs and
    points by its inverse square, bricks by the inverse square of the resolution and the radius), with more headroom
    (1.5) and never below a first field's estimates. Else every change ran each unit's field twice: 1aon (21 units)
    from 1.4 to 5 Å took 42 fields and 7.6 s; now 21 in a sweep of ten probes from 1.4 to 6 Å and back.
  - **The atom pass**: a buried atom (a circle, no exposed arc: the flags are the circles', computed before it with
    bricks) tests no face; a face's occlusion test first against the neighbour that obscured the column's last point
    (the CPU's `lastClip`). The owner passes (the faces', arcs' and points' second pass) only where the owner is read,
    the ends of crossed edges within a cell of the level (`ownerMatters`); the SAS distance's owners only where a cell
    reaches the probe radius. 7qpd: the atom pass 9.95 → 5.5 ms at 0.25 Å, 1.8 → 1.2 ms at 0.5 Å; the field pass 18.3
    → 13.5 ms at 0.25 Å; the field 26.6 → 21.8 ms at 0.25 Å; a trajectory frame 12.7 → 10.7 ms; the same triangles.
  - **Timing**: the field and its isosurface in a `GraphicsTimer` group (`createMolecularSurfaceTextureMesh`, timing
    mode), its passes listed.
  - **Open: long dispatches at very large probes.** 7qpd at 10 Å: the circle pass 202 ms and the atom pass 91 ms, each
    one dispatch, which holds the GPU's queue (frames wait for it); split into dispatches submitted apart, frames
    could run between. Below about 8 Å each is a few tens of milliseconds at most.
  - **Twins** (atoms of the same centre and radius) are not neighbours, and a circle is not classified against a twin
    of either atom, on the CPU too (`isTwin`): their spheres touch everywhere, so f32 and f64 rounding buried
    different circles.
  - **Measured** (Dawn on an RTX 4070 Ti, Node; heavy atoms as one set; the field alone, to the last pass done):
    1crn 327 atoms 3 ms (CPU 35 ms), 1cbs 1213 atoms 6–7 ms (CPU 90–120 ms), 7qpd 11.5 k atoms 68–120 ms (CPU
    0.8–1.2 s) at resolutions 1 and 0.5, with the lists on the CPU. On 7qpd about 32 ms were the CPU's neighbour
    lists and 21–28 ms the atoms and circles up to the readback: the lists on the GPU since (see Step 2 as built).
- **Measured before the switch** (Node, the unit visual's fields and CPU marching cubes; 1crn, 1cbs, 7qpd at
  resolutions 1 and 0.5, the sampled field at 36 positions):
  - **Correctness**: the exact field is never above the sampled one near the surface (both bound the true distance),
    and 360 samples a circle converge to it within 0.022 Å.
  - **Quality of 36 samples**: mean 0.004–0.009 Å too far, worst 0.18–0.29 Å, 0.3–0.6% of the voxels near the
    surface off by more than 0.1 Å. On 7qpd, short exposed arcs without a sample lose their probe positions: voxels
    left at the "deep inside" value, so crevices filled.
  - **Time**: the exact field is about as fast as the sampled one (7qpd 0.5: 1535 against 1449 ms in all, the circle
    pass 754 against 674 ms; 1cbs 0.5: 148 against 156 ms).
  - **7qpd's split at 0.5**: atom pass 456 ms, circle pass about 750 ms (classifying 215 k pairs about 290 ms,
    arcs' voxels about 350 ms, vertices' voxels about 60 ms), marching cubes 300 ms.
  - **Of 215 k pairs**: about 100 k buried, 86 k covered all round (no exposed arc), 28 k exposed arcs, 18.7 k exposed
    vertices. The sampled pass tests 7.7 M samples, 1.5% exposed, and visits 119 M voxels; the exact pass visits 26 M
    for arcs and fewer for vertices.
  - **Tried and dropped**: arcs scattered in 45° pieces (more visits from overlapping boxes); the visit count is not
    what limits the arcs (halving it gained 10%).
  - **Not tried yet**:
    - per-row overhead in the arcs' loops (a square root and two divisions a row, about 3 voxels a row at 0.5);
    - classifying pairs once for both atoms;
    - leaving out atoms whose SAS sphere is buried.
- Sources: Plateau-Holleville, Maria, Mérillou, Montes, _Efficient GPU computation of large protein Solvent-Excluded
  Surface_, TVCG 2024 (hal-04550117, "TVCG24" below); Quan & Stamm, _Mathematical analysis and calculation of
  molecular surfaces_, JCP 2016 (preprint hal-01205580, "QS" below: the SES as a level set of the signed distance to
  the SAS, the closest-point theorems, the singularities, exact areas and volumes); Edelsbrunner, _Deformable smooth
  surface design_, 1999 (the skin). Yan et al., _Molecular skin surface-based transformation visualization_, J.
  Healthcare Eng. 2017 (PMC5415869) is about morphing one skin into another without rebuilding the Delaunay complex,
  not about building a skin; useful only for its definitions (mixed cells, eq. 7–8) and for trajectories later.

## Why

- **The SES is the slowest surface and the only one without a GPU path.** `calcMolecularSurface`
  (`core/math/geometry/molecular-surface.ts`) fills the grid on the CPU in two passes, an atom pass and a circle pass
  (section CPU), about 1.5 s for 7qpd at resolution 0.5 with the marching cubes. The marching cubes are always on the
  CPU (`molecular-surface-mesh.ts`, `computeMarchingCubesMesh`). The Gaussian surface has had a compute path for a
  while (`gaussian-surface-mesh.ts`: density, then `extractIsosurface` into the vertex arena, drawn indirectly).
- **The field was sampled, not exact** (fixed on the CPU in step 0). The circle pass sampled 36 probe centres per
  circle, whatever its radius, so concave patches came out dented or ridged and short exposed arcs could be missed.
- **The skin is wanted as a second smooth surface.** The skin is smooth and free of self-intersections by
  construction, and needs no singularity handling. Its usual construction needs a weighted Delaunay complex and its
  mixed cells, which is hard on the GPU.

## What the SES is, the form this plan uses

QS §3, §5.1: let the SAS be the union of the balls `B(c_i, R_i)` with `R_i = r_i + r_p`, and `f_sas` the signed
distance to its boundary (negative inside). Then `f_ses = f_sas + r_p`, and the SES is its zero set. This is the
complete SES (QS's cSES): inner cavities that a probe fits are included. The exterior SES (eSES) is what `floodfill`
already gives. Outside the SAS, `f_sas(x) = min_i (|x − c_i| − R_i)` (QS lemma 4.1). Inside, the nearest point on
`∂SAS` is one of three kinds:

1. **Face** (QS thm 4.1): the radial projection of `x` onto sphere `i`, when it lies on an exposed patch of the sphere
   (no other SAS sphere contains it). Its region is the spherical sector from `c_i` to that patch.
2. **Edge** (QS thm 4.2): the point of a circle of spheres `i, j` in `x`'s half plane through `c_i c_j`, when it lies
   on an exposed arc (no third sphere contains it). Its region is the closed triangle (that point, `c_i`, `c_j`) swept
   over the arc: a double cone.
3. **Vertex** (QS cor. 4.1): an SAS intersection point that no fourth sphere contains (a concave patch's probe centre),
   the nearest among those. Its region is the rest of the SAS's inside (polyhedra).

These three kinds of region partition the SAS's inside without overlap (QS §4.3, a Voronoi-type diagram). So two
evaluations are exact:

- **Minimum over valid candidates** (the GPU's per-voxel form): every valid candidate lies on `∂SAS`, so none
  undercuts the true distance, and the true nearest point is among them.
- **Per primitive over its own region** (the CPU's scatter form): each voxel is written by the primitive whose region
  holds it. With a running minimum, the region tests only bound the loops; they are not needed for correctness.

Singularities need no handling, because the field is a distance (QS §5.2):

- cusps on a torus whose arc's radius is below `r_p` (the closest points on the axis `[c_i, c_j]`);
- singular arcs where nearby probes cut a concave patch (QS lemma 5.1: the patch minus the balls of radius `r_p` at
  the intersection points within `2 r_p`).

The marching cubes see them as creases, as they do now. The current CPU code is the same field, with (2) and (3)
replaced by 36 circle samples.

**What the sampling costs in quality.** A sample is a valid probe centre, so the sampled field never undercuts the
exact one. At a concave patch, the nearest point `x_m` is a vertex. Moving from `x_m` along an arc can only increase
the distance, so a sample `δ` along the arc is off by between `δ²/(2 r_p)` and `δ`.

- With `Δ = 2π r_c / 36`, `δ < Δ` is 0.45–0.55 Å for the usual 2.5–3.2 Å circles. The surface bulges into concave
  regions by up to that much, against a grid of 0.5 Å.
- An exposed arc shorter than `Δ` may hold no sample: its probe centres are lost and small crevices fill.
- On tori the error is about `(Δ/2)² / (2 r_p)`, 0.03–0.06 Å: a faint ripple.
- The exact field leaves the marching cubes' own error: on the concave spheres about `h² / (8 r_p)`, 0.02 Å at
  `h = 0.5`.

**Proposed: the field, not patches.** A grid of `d(x, A) − r_p`, with the nearest atom's group, read by the existing
compute marching cubes. The surface then reuses all the mesh paths (themes, picking groups, color smoothing,
transparency, clipping, export, XR, the vertex arena). Why not TVCG24's patches drawn by ray casting: that needs a new
geometry kind and renderer (impostors of tori and clipped spheres, sphere tracing) that none of the above works with
yet. It stays open as a later option (below).

## Pipeline (WebGPU, compute kernels)

All buffers are scratch buffers (`getScratchBuffer`). The output is the rgba fp16 3d texture the Gaussian compute path
uses: group packed in rgb, value in alpha (`DensityInput`, `packedGroup`). Storing `d − r_p` keeps fp16's precision
where the iso level is, 0.

1. **Atoms**: position and SAS radius (`vec4`), and group, uploaded. Then a cell grid with cells of at least
   `2 · R_max`.
   - **Proposed: the cell grid built on the CPU** (`GridLookup3D`'s buckets: offsets and sorted indices), uploaded with
     the atoms.
   - Why: it is O(n), a few ms per 100 k atoms, and one less set of kernels to get right first. A counting sort on the
     GPU (count by atomics, `prefix-sum.ts`, scatter) replaces it in step 5 if the profile says so.
2. **Circles** (`ses-circles`, a thread per atom): pairs `i < j` with `|c_i − c_j| < R_i + R_j`. Each pair is
   classified against `N(i)` (TVCG24 §4.1) as **buried** (inside a third sphere: dropped), **full** (no third sphere
   meets it), or **intersected**.
   - Visible circles are compacted by an atomic counter: atoms `i, j` and a flag; the centre, radius and normal are
     recomputed where needed (TVCG24's compute-over-store).
   - About half of all pairs are buried, and half of the rest intersected (TVCG24 fig. 11).
3. **Vertices** (`ses-vertices`, a thread per intersected circle; a workgroup per circle as TVCG24 algorithm 1 if
   divergence costs): for each `k > j` in `N(i) ∩ N(j)` whose circle with `i` is intersected, the two intersection
   points. Each point is kept when no sphere of `N(i)` contains it, and written as a point and its triplet's
   `i, j, k`.
   - Capacity comes from the visible intersected circles times a mean (TVCG24 §5.4).
   - An overflow is counted and the stage runs again with the count, as surfaces missing pages are extracted again
     (`gpu-surface-buffers.md`).
4. **Binning**: circles (by centre) and vertices into the same cell grid on the GPU (count, prefix sum, scatter). The
   field queries them by distance.
5. **Field** (`ses-field`, a thread per voxel, slabs of slices as `gaussian-density.ts` does):
   - `s = min_i (|x − c_i| − R_i)` over the cell neighbours.
   - `s > 0`: outside the SAS, so `d − r_p = r_p + s` (clamped).
   - `−s > r_p + h√3`: deep inside, clamped to `−band`, since `d(x, A) ≥ −s`.
   - Otherwise, the narrow band: the minimum over the three candidate kinds, each validity test against the cell
     neighbours. The group is the face's atom, the nearer of the edge's two by projection (as the CPU does now), or
     the vertex triplet's atom nearest `x`.
   - Only band voxels do the candidate work. That is a thin shell, so the cost is about the surface's area, not the
     grid's volume.
6. **Marching cubes**: `extractIsosurface` at level 0 into the vertex arena, as `createComputeGaussianSurface` does
   (`computeTextureMeshIsosurface`, the vertex estimate, the bounding sphere expanded by `R_max`).

Grid sizing, slabs and limits follow the Gaussian compute path: `ensureComputeResolution`,
`getComputeDensityMaxCells`, and the 3d texture limit. Small surfaces stay on the CPU, as `SmallSurfaceCells` and
`SmallSurfaceAtoms` decide for the Gaussian surface: a compute path has a fixed cost of about 6–7 ms there. That
threshold is re-measured for this path.

## CPU (exact, in core)

Built (`core/math/geometry/molecular-surface.ts`): the same field as the GPU's, scattered per primitive (decision
3B). The group field is the former code's, so the marching cubes, `floodfill` and `includeParent` see no difference;
the `inside` voxels are unchanged. Exact within `tube` (the iso level and two cells); deeper the voxels are inside
(the unvisited value) or hold a face.

The stages, in this order:

- **Circles found first** (2–4 below, recorded in lists), then the atom pass, then the arcs and points written:
  an atom with a circle but no exposed arc is **buried** (an exposed patch of a sphere with a cap is bounded by
  exposed arcs), and the atom pass only marks its voxels inside, without its neighbours or occlusion tests (all of
  which would fail). The writes recompute each circle's frame (`circleFrame`), as the GPU does.
- **Measured** (Node, 7qpd heavy atoms, resolution 0.5 / 1; before → after): the field 1346 → 1014 / 892 → 727 ms.
  The atom pass 443 → 288 ms, the arcs' voxels 470 → 274 ms (the cylinder cut, item 3); classifying the circles about
  330 ms is now the largest part.
- **A circle's neighbours from shortly before where the atom's last circle was covered** (`lastCover`, 16 before,
  from 96 neighbours): the lists are in spatial order and an atom's circles near each other, so the neighbours that
  closed the last circle close the next one sooner. At 5 Å a circle visited about 130 of its atom's 329 neighbours and
  folded 56 intervals before it was covered (82 % of the circles; 18 % buried by one neighbour, under 1 % exposed).
  7qpd at 0.5 Å: the classification 1.4 → 0.85 s at 3 Å, 5.1 → 2.1 s at 5 Å; none at 1.4 Å (about 42 neighbours).
  Fewer candidates a circle (a lookup about its centre) would trim the visits only, not the intervals: not done.
- **The intervals folded into their union as they come**, as the GPU's circle kernel (the same segments, ties and
  wrap): the classification on 7qpd at 0.5 Å 330 → 282 ms at 1.4 Å, 1.74 → 1.29 s at 3 Å, 8.8 → 7.0 s at 5 Å (the
  field 10.5 → 8.8 s). Less than on the GPU (where the circle pass fell 852 → 22 ms): on the CPU the loop over a's
  neighbours dominates, about 500 an atom at 5 Å, each tested until the circle is covered or the list ends. Fewer
  candidates a circle (a lookup about its centre, not all of a's neighbours) would be next: perhaps a third less.
- **Classifying the circles, left as it is** (measured: 7qpd's 222 k pairs, 105 k buried, of the rest 92 k covered all
  round): finding the neighbours about 60 ms, phase 1 about 65 ms, phase 2 about 100 ms, the sort and sweep about 75 ms.
  Most of phase 2 and the sort is spent on circles covered all round, which only the sorted sweep tells (no cheaper
  exact test). The twin test after the reach tests and the plane only for circles phase 1 keeps: no measurable gain.
  The CPU path matters on WebGL only (WebGPU: 21 ms).

1. **Faces**: the atom pass, exact for exposed atoms; rows cut to the ball. A face deeper than `tube` is not tested
   (within `tube` an arc, a point or another face is less), on the GPU too.
2. **Circles**, per pair `a < b` in `N(a)`, in two phases:
   - **Phase 1**, from the axis, centre and radius alone: a neighbour containing the whole circle buries it (the
     neighbour that buried the last circle is tested first). The others that meet it are listed, after a cheap
     rejection by the distance to its centre.
   - **Phase 2**, for circles that survive: each listed neighbour covers an angular interval `φ ± α`, with
     `cos α = (r_c² + |w|² − R_k²) / (2 r_c ρ)`. Its ends are kept as unit vectors in the circle's frame, ordered by a
     pseudo-angle, so there is no trigonometry: most circles here (86 k of 114 k on 7qpd) are covered all round.
   - **Slivers**: an interval's length from its ends' pseudo-angles, ends that rounded past each other undone by
     `cos α` (`intervalLength`, CPU and GPU alike): a narrow one is a sliver of no length, a wide one all round. A
     sphere all but tangent to a circle (1cbs: a sliver of 0.01°) rounded `cos α` to 1 in f32, its ends onto each
     other, and its length wrapped to a full turn, covering the circle all round: the arc lost, the field up to 0.6 Å
     off. Synthetic tests did not meet one; a protein did.
   - **The gaps** of the intervals' union are the exposed arcs. A gap's ends are exposed SAS intersection points,
     each written once, from the circle of its two lowest atoms. A circle without intervals is exposed whole.
3. **Arcs' voxels**: in the arc's bounding box widened by `tube = r_p + 2h`, each row cut to the ball
   `|w| < r_c + tube`, the slab `|h| < tube` and the cylinder `ρ ≤ r_c` (QS thm 4.2: an arc is a voxel's nearest point
   only in the triangle of its point and the two centres, all within `r_c` of the axis; a quadratic in z per row), the
   angular test before the radial square root; the GPU's columns alike. Two cells, all the marching cubes read: the values at the corners of
   the edges the surface crosses (a cell from it) and the central differences of their normals (a cell further; the
   distance changes by at most a cell between neighbours). One cell gave the right vertices but the unvisited value
   (1001) beyond it spoilt the normals: faceted dark triangles where concave patches meet.
   - The value is the distance to the circle, `√(h² + (ρ − r_c)²)`, where the nearest circle point is on the arc (2d
     cross products with the arc's end directions).
   - The group is the nearer atom by the side of the circle's plane, as before.
4. **Intersection points' voxels**: within `tube` (rows cut to the ball), the distance to the point. The group is the
   atom the voxel's direction from the probe centre points closest to. Where probes overlap, the running minimum
   gives the singular arcs of QS lemma 5.1.

**Tests** (`_test/molecular-surface.test.ts`):

- one atom;
- two atoms, a torus and one with cusps, against the closed form;
- three atoms: the intersection point on the symmetry axis;
- a buried atom (the field unchanged);
- a random cluster: never above the distance to densely sampled exposed SAS points, and within their spacing of it;
- the pinned cases re-pinned on the exact field.

## Molecular skin surface

The skin of weighted points `b_i = (z_i, w_i)` with shrink factor `s ∈ (0, 1]` is the boundary of the union of the
shrunk balls `√s · b` over all convex combinations `b ∈ conv(B)`. A convex combination is the weighted point whose
power function is `Σ λ_i π_i`, where `π_i(x) = |x − z_i|² − w_i`. Then `z = Σ λ_i z_i` and
`w = Σ λ_i w_i − Σ λ_i |z_i − z|²`.

- **Atoms**: `w_i = r_i² / s`, so the shrunk atom balls are the van der Waals balls. The body contains the vdW union,
  and `s = 1` gives that union.
- **An implicit form without the Delaunay complex** (derived for this plan; to be checked in step 0): writing out
  `π_{√s b}(x) = |x − z|² − s w` gives `F(x) = min over λ in the simplex of (1 − s) |x − Σ λ_i z_i|² + s Σ λ_i π_i(x)`.
  - The body is `{F ≤ 0}`.
  - `F` is convex in `λ` (a squared norm of an affine map plus a linear term), so each voxel solves a small convex QP
    over the simplex of nearby atoms.
  - The minimizer's support is a Delaunay simplex (at most four atoms), but nothing here builds one.
- **The field for the marching cubes**: at the minimizer, `F = |x − z*|² − ρ*²` with `ρ*² = s · w*`, so
  `√(F + ρ*²) − ρ*` is a signed distance to the active mixed ball. It is exact on sphere patches and close on
  hyperboloid patches, which keeps the vertices placed well where `F` itself is quadratic in distance. The group is the
  atom with the largest `λ*`.
- **Band**: `F ≥ s · min_i π_i(x)`, so voxels outside every unshrunk ball (`|x − z_i| > r_i / √s`) are outside. Voxels
  inside a vdW ball are inside (`F ≤ min_i π_{√s b_i}`). Only the shell between the two solves the QP.
- **Open, settled in step 0**:
  - The solver: projected gradient or Frank–Wolfe with a fixed count of iterations and then an exact solve on the
    active support, against an exact enumeration on the CPU.
  - The candidate radius: which atoms can be in the support, measured against a solve over all atoms within a large
    radius.
  - A default `s`, chosen against the SES at 1.4 Å, judged by eye on images, not by a metric alone.
- Why not the mixed-cell patches: exact, but they need the weighted Delaunay complex. That would be the CPU (as Yan et
  al. and Chavent do for phase 1) or a GPU power diagram (Basselin et al. 2021), a much larger piece of work for the
  same mesh. Kept as a later option, with ray-cast quadric patches.

## Decisions

1. **Field and marching cubes, or analytic patches with ray casting.** **Proposed: field and marching cubes** (above).
   Patches are the later option, after both surfaces exist as meshes.
2. **Where the skin lives.**
   - **A**: a `type` select in the molecular surface representation (`ses` with `probeRadius`; `skin` with
     `shrinkFactor`), with the visuals, kernels' scaffolding and params shared.
   - **B**: a representation of its own (registry, presets, Prism, MVS names).
   - **Proposed: A**: both are a field on a grid and its isosurface, and B multiplies the registry entries for one
     param.
3. **The CPU path.** **Taken: B**, the exact field, replacing the sampled one outright. `probePositions` removed (a
   v6 break, recorded); the sb-ncbr tunnels keep their own copy of the sampled algorithm and its probe positions. The
   quality presets set 12–72 positions, so the low presets' sampled pass was cheaper than the 36 measured; the exact
   pass costs the same at every preset.
4. **WebGL.**
   - **A**: the CPU path.
   - **B**: the field stage as a grid3d fragment program, with circles and vertices in float textures, and the
     existing atlas marching cubes.
   - **Proposed: A first**; B only if WebGL2 users need large SES surfaces.
5. **Cell grid on the CPU or the GPU**: **Taken: the GPU** (the CPU first; 32 ms of 7qpd's field moved, the field
   3.3× faster in all).

## Steps

0. **Exact CPU field** (core: `math/geometry/molecular-surface`). Done.
   - First, the current split: the commented timers of `calcMolecularSurface` (atom pass, circle pass) on 1crn, 1cbs
     and 7qpd at resolutions 1 and 0.5.
   - Tests:
     - a sphere;
     - two spheres (the torus in closed form, and a cusped one with the arc's radius below `r_p`);
     - three spheres (a concave patch and its probe centre);
     - a buried atom;
     - overlapping probes (QS lemma 5.1's singular arcs);
     - the field's sign everywhere;
     - the band's limits (a value wherever the marching cubes read one).
   - Compared with the current field: time per stage, and the meshes' distance (vertices to the exact surface) on the
     same structures.
   - Mesh area and enclosed volume against QS table 1 (1ETN, 1B17, 101M at `r_p = 1.5`: complete and exterior SES and
     SAS), a sanity check by hand (no test: it needs the entries' files). Their input, found by the SAS (its area by
     Shrake–Rupley, no SES involved): Bondi radii, every atom of the file with the waters (1ETN +0.3 %, 1B17 −0.02 %
     area, SAS volume within 0.4 %; 101M's area −1.5 %: something of its input still differs, the iron's radius
     perhaps). Resolution 0.15, 1B17: the areas within 0.2 % (complete 3394 / 3400, exterior 3353 / 3359, the cavities
     41.0 / 41.1 Å²), the SES volumes 1 % above (8174 / 8090 Å³), 1ETN 0.7 % above; the SAS volume −0.00 %. The field
     is exact there (never above the distance to dense exposed SAS points, at every probed voxel near the level; their
     difference the samples' spacing), and the voxels count the mesh's volume: the table's SES volumes are about 1 %
     low (overlapping probes' regions counted twice in `V_Rs`, QS eq. 5.32, perhaps).
1. **SES kernels on WebGPU**: circles, vertices, binning, field, into the density texture.
   - Dawn tests: the GPU field against step 0's at every voxel within fp16 tolerance; the groups the same away from
     ties; the overflow re-run.
2. **The visual**: `MolecularSurfaceTextureMeshVisual`, unit and structure, chosen by `selectVisual` as the Gaussian
   surface does.
   - `tryUseGpu`, the fallback reasons logged (`floodfill` and `includeParent` stay CPU), the size threshold, color
     smoothing and wireframe.
   - Visual cases `molecular-surface-gpu` (unit and structure), and `pnpm benchmark` cases (CPU sampled, CPU exact,
     WebGPU; 1 k, 10 k, 100 k atoms; resolutions 1 and 0.5).
3. **Skin** (decision 2), after the SES is done:
   - first a CPU reference (core: a `skin-surface` module), tested on one ball (a sphere), two balls (a hyperboloid
     neck, its waist `√(r² − s d²/4)` in the mid-plane) and the solver against an enumeration of supports;
   - then the field kernel and the param, and visual cases beside the SES.
4. **Defaults**: the CPU/GPU threshold re-measured: done (`40 × resolution²`, at most 100: Step 2 as built). The default resolution stays as it is
   (decided).
5. **Trajectories**: done. A frame recomputes the field and its isosurface (a conformation change rebuilds the
   geometry).
   - Each unit (`unit <invariant id>`) or structure keeps the last field's needs per atom (neighbour entries, arcs,
     points, the most neighbours), and the next field's capacities are those plus a tenth: no rerun for a short
     capacity in a playing trajectory. Without them every frame ran twice.
   - The circle kernel's private memory limited the threads in flight: the ends of the intervals are computed again
     for the few exposed ones (no arrays of their directions), and the intervals sorted in place (no order array).
   - The field's commands are three labelled passes (neighbours, atoms, circles) for GPU timing.
   - Measured (`pnpm benchmark --filter 'frames/molecular-surface/*' --gpu-timing`, a 10 k atom globule, resolution
     0.5, Chrome on an RTX 4070 Ti): a frame 45.6 → 23 ms; the circles 11.3 → 6 ms of about 12 ms on the GPU. The
     rest is on the CPU and in waits (the counts' readback); the large buffers are already kept between fields.
   - Many units (`frames/molecular-surface/chains-*`, chains of 200 atoms at resolution 1; 3j3q has 1356 chains): a
     frame cost about 1 ms a unit, 0.3 ms of it on the GPU. Units do not wait on each other (the CPU profile's idle is
     the frame's end, waiting for the GPU); the cost was each field's and extraction's setup, and their readbacks:
     - the field's buffers kept per context between fields (`getScratchBuffer`), its kernels per context and the
       extraction's per surface (`KeptKernels`, their cells updated per computation): the same resources, the same
       bind groups and uniform slots, not created again a unit and frame;
     - one readback a surface, not three: the extraction's table header, the arena's free count and the field's check
       (`deferCheckRead`, `alsoRead`) in one map (a staging buffer, a submission and a map each);
     - a scratch buffer's release timer armed once, not reset per use.
   - 1000 chains 959 → 350 ms a frame (296 ms on the GPU), 100 chains 72 → 38 ms; the globules as before (10 k at 0.5:
     10.7 ms). What is left is the GPU's per unit (about ten passes a unit, 0.3 ms at 200 atoms): one field for all
     units of a structure (per-unit segments in one set of dispatches) would take it, a decision of its own (a
     surface per unit in the arena), not taken: measured first on a structure where it matters.
6. **Later, measured first**: the cell grid on the GPU (done); analytic normals (the field's gradient is
   `(x − nearest point) / d`); TVCG24's ray-cast patches as decision 1's other option; the exact SES and SAS area and
   volume (QS §4.4, §5.3: Gauss–Bonnet per patch, volumes per Voronoi-type region). These would come from the same
   circles, arcs and vertices, plus the patches' loops (QS §6), for analysis rather than drawing.
   - The field in a sparse band of bricks (memory: 24 B a cell of the whole box now):
     [sparse-band-grid.md](sparse-band-grid.md).

## Not in scope

The ligand-excluded surface, exterior-only surfaces (TVCG24's cheaper variant: the field gives the complete surface,
and `floodfill` removes cavities as now), and changing other surfaces' paths.
