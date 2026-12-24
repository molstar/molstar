# ATOMS: a pack's atoms read on the GPU by every surface

**State**: steps 1 to 3 built ("What came of it"); 4 planned.

**Question**: can molecular and blob surfaces read a pack's atoms as Gaussian surfaces do (`gd-gather`,
[resident.md](resident.md) "A target's atoms on the GPU"), with no pass over the atoms on the CPU?

## What is there

| representation    | a pack's atoms today                                                                                                                                                              |
| ----------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| spheres           | drawn from the pack's own 8 bytes an atom (`SphereSites`, `tSite`; WebGPU, WebGL2), merged once a target, every level a stride of them. Nothing to build                          |
| Gaussian surface  | decoded on the GPU, kept for later surfaces                                                                                                                                       |
| molecular surface | made on the GPU, its atoms decoded, copied, stacked and interleaved on the CPU for each surface; an array for the CPU's field filled even where the GPU makes it                  |
| blob surface      | made on the CPU alone for targets; structures have a batched GPU path                                                                                                             |
| all surfaces      | the far octahedron of a target at load: up to five passes over its atoms, a closure an atom (`getTargetFarStart`, `createTargetOctahedron`, `getSitesSurfaceMaxGrid`, `PrincipalAxes`) |

Measured (WebGPU headless, low, tolerance 8, one run each, self times of the main thread summed by hand):

| case                                        | whole | atom work, about |
| ------------------------------------------- | ----- | ---------------- |
| `yeast_cell_atoms`, load, Gaussian          | 9.4 s | 3.5 s            |
| `yeast_atoms_3x3x3`, load, blob             | 3.0 s | 1.7 s            |
| `yeast_cell_atoms`, zoom, molecular         | 8.8 s | 2 s              |
| `yeast_atoms_3x3x3`, zoom, molecular        | 1.5 s | 0.4 s            |

The cell's molecular zoom also stalls 1.9 s at its start: the CPU's search for nearest copies builds its grids and
spheres (`tellWants`, `getMemberGrid`). The list has a second object there, of CPU meshes: probably targets the GPU
could not make (`setGpuUnfit`); how many and why is not looked at.

## Steps

1. **The octahedra's passes in one**: over the quantized integers directly, no closure and no decoded copy: sums,
   second moments and radii by type in one pass, the box along the axes in a second, both kept by the sites. On the CPU:
   a few numbers a target, needed there at load; a GPU reduction would add a readback. Every surface type gains. Test:
   the same octahedra as before within float rounding.
2. **Molecular surfaces gather on the GPU**: `gd-gather` made a kernel of its own file, its quads optional, the probe in
   the radius table; `computeMolecularSurfaceField` takes packed atoms. What its plan reads on the CPU comes without a
   pass: the neighbour grid from the targets' boxes, not the atoms' bounds (a little looser: the same neighbours), the
   mean and largest radius once a target. The CPU's field input made only where that field is asked for. The kept atoms
   are the same store. Test: as the Gaussian one, alone and in a batch, against the CPU-gathered.
3. **The molecular stall**: count the unfit targets and why; then either make them fit or let their object's wants be
   read back as the others'.
4. **One copy for all that draw a pack's atoms** (asked for by the author), WebGPU off the page store. Surfaces and
   spheres read the same 8 bytes an atom (`PackedAtoms`, `tSite`: int16 x, y, z and a type), yet a list's surfaces keep
   theirs, another representation's again, and its spheres a third.
   1. **Between surfaces**: the store the context's, not a list's; a target's atoms found by the pack's array they are
      in, counted by the lists that use them, dropped with the last. Small; worth it where two representations of a pack
      draw surfaces.
   2. **With spheres**: a merged spheres object reads its members' sites from the store instead of a layer of its own:
      the segment carries where a member's begin there, the item binds the store's buffer in one of its 4 pages
      (`MaxDataPages`), the raster's compute pass (`getDataLayer`) the same.
   - To settle: a buffer grown is another one, and bindings and recorded draws follow it (grow in pages, or make room for
     the pack once); bound whole, so within `dataBindingSize`, else a layer as now; a coarse stride is other sites, kept
     beside them; spheres' second color by site keeps the member's own index.
   - **Measured** (low, tolerance 8, the whole view then a zoom to a quarter, one run each): it saves GPU memory alone.
     Merging does not copy the atoms on the CPU (`SegmentedArray`: the pack's own arrays as parts, one array for all of
     a pack's targets), and all writes of a load of 3 to 6 s take 0.05 to 0.2 s.

     | pack, drawn                             | a copy, full | twice on the GPU | of the nine largest kinds there |
     | --------------------------------------- | ------------ | ---------------- | -------------------------- |
     | `yeast_atoms_3x3x3`, spheres + Gaussian | 105 MB       | 103 MB           | about a fifth              |
     | `yeast_atoms_3x3x3`, Gaussian + molecular | 105 MB     | 103 MB           | a twentieth                |
     | `yeast_cell_atoms`, spheres + Gaussian  | 163 MB       | 122 MB zoomed    | about 1.5%                 |

     So 1 is worth its small cost and 2 is not yet: the cell's memory is elsewhere (below).
   - WebGL2 reads data textures and has no compute: as now.

## What came of it

The same cases after steps 1 to 3, one run each:

| case                                 | before | after | longest gap of the main thread |
| ------------------------------------ | ------ | ----- | ------------------------------ |
| `yeast_cell_atoms`, load, Gaussian   | 9.4 s  | 4.6 s |                                |
| `yeast_cell_atoms`, load, molecular  | 9.1 s  | 4.4 s | 0.95 to 0.46 s                 |
| `yeast_atoms_3x3x3`, load, molecular | 4.9 s  | 1.6 s | 0.34 to 0.22 s                 |
| `yeast_atoms_3x3x3`, load, blob      | 3.0 s  | 1.1 s |                                |
| `yeast_cell_atoms`, zoom, molecular  | 8.8 s  | 5.8 s | 1.95 to 0.33 s                 |
| `yeast_atoms_3x3x3`, zoom, molecular | 1.5 s  | 1.3 s | 0.19 to 0.26 s                 |

- The stall: no target was unfit. Three of a single atom (ions, 9.9 M copies of the cell's 31 M) were left to the CPU,
  as the field was thought to want two atoms; it makes one as well, so the list is one object again.
- Images of the zoomed cell: 388 of 1,024,000 pixels differ by steps 1 and 2 (8 by more than 8 levels), 4,115 with the
  ions on the GPU (513): their levels picked by the GPU now.
- What is left of the molecular zoom is mostly the GPU's: its circles (`ses-circles`) about two thirds of the passes
  timed.

### Found while measuring step 4, not looked into further

- **Spheres' load was mostly `estimateLayoutDimension`**, for its levels' strides: 2.2 of 3.3 s (`yeast_atoms_3x3x3`),
  3.7 of 6.1 s (the cell). Built: the estimate 40% faster with the same values (its sample in cells, no random
  branches), and a target's `dimension` kept in the pack. `yeast_atoms_3x3x3` as spheres drawn after 4.6 s before, 3.6
  with the estimate, 2.2 packed again. Packs written before estimate as they load.
- **The cell's GPU memory is culling's**: `merged culling` 2.7 GB for spheres alone, 4.5 GB with a surface list beside;
  `sphere raster chunks` 2.1 GB.
- The cell's zoom with both drawn settled slowly: the card's memory ([switch.md](switch.md)).

Not planned: atoms kept for the page store's lists.

**Done when**: steps 1 to 3 measured by the same cases, the images
compared, the spec's bullet extended.

## Close

**The question's answer**: yes for a list's surfaces, which read its pack's atoms on the GPU; one copy of them for
several representations is not built (the author: "No sharing yet").

1. **Lanes**: CLOSE-ATOMS ([its brief](../briefs/close-atoms.md)).
2. **Tests reached**: quick 3,821 (graphics, model, plugin), medium 89, WebGPU 235. Not run: heavy, native GL, real packs
   since the fixes.
3. **The options across their range**: probe, resolution, quality, tolerance, on the store and off it, drawn and packed
   against gathered. Single atoms within 20 % only (the grid's rounding).
4. **Measures**: above; none since the fixes.
5. **A fresh review** ([its brief](../briefs/review-atoms.md)): nothing blocking. Fixed, each with a test failing without
   it: octahedra of flat or collinear points with no volume; the store making a buffer after its dispose; a batch of small
   targets extracted again and again for too few bricks (4 fields to 1 at 1 Å; units of 20 to 50 atoms at 0.4 to 0.5 Å
   may still run short).
6. **Records**: the findings row, the followups, the specs' bullets.

## Follow-ups

After this thread (the author), each resting on steps 1 and 2.

- **Blob surfaces on the GPU for targets**: no recorded reason against it. The list was CPU-made while GPU surfaces
  were made one after another and their copies uploaded again a frame; both are gone. The structures' path
  (`computeArenaBlobSurface`) takes plain atoms, batches, and extracts into the vertex arena, so it needs no new
  kernel but the gather. Timed on 536 targets of `yeast_atoms_3x3x3` (1.7 M atoms, `blobSize` 30, ellipsoids), a
  surface each: 0.38 to 0.51 s in batches of 256, 0.3 of it atoms gathered on the CPU, against 0.29 to 0.40 on the
  CPU, its atoms included: no gain without step 2's gather, about a third of the time with it (0.06 to 0.1 s and what
  the gather costs the GPU). The main thread is let go meanwhile, and the list gets the other GPU surfaces' levels:
  copies resident, levels picked on the GPU, finer ones made as wanted.
  - A `'blob-surface-gpu'` choice beside the two others' (`getTargetGeometryChoice`, `isGpuSurfaceChoice`), `tryUseGpu`
    for blobs (on by default, as the structures'), the CPU where the GPU's limits or the props refuse (spherical
    harmonics past the degree or unregularized, no compute).
  - Its surface by position, sites or structure, its arena `lodArena`'s, its levels' grids the CPU's (5, 10, 20 Å made
    coarser by the blobs' size): at `blobSize` 30 all three are 20 Å, so one coarser level, not three alike.
  - The vertex estimate counts bins by a pass over the atoms (`getOccupiedBins`), and the mapped groups another: the
    bins kept once a target, or bounded by the box and the count.
  - The count reserved before the real one is read was 2.8 times it at 10 Å and 12 times at 20 Å (1.65 M for 0.13 M
    vertices): lower it for small targets.
  - Tests: the surface against the CPU's, in a batch and alone; the fallback; copies and levels as a Gaussian list's.
    The counts already agree within 0.2%. Look at it: the GPU's clusters are not the CPU's to the atom.
- **Sites not quantized** (mmCIF), only if wanted: a second gather reading float positions and radii, 16 bytes an atom.
