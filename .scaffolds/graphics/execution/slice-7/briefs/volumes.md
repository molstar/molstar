# Lane CANVAS, stage 2: slices from the grid's texture, their slab, a surface made in a worker

**Model**: strong. **Base**: the integration branch.

**The design** is `drafts/volumes.md`, agreed, its eight questions answered as recommended; the slab is a `MappedStatic`
by its radius, its `SlabAggregation` exported. Where the code proves a rule wrong, stop at that rule, say so in the
report and go on with what does not depend on it.

**Items**, in the draft's order, a commit each or more:

1. The CPU image's placements, its texel's size, and the marks by instance (`visual.ts`).
2. The array conversion to half floats in core, taken by direct volumes and the isosurface's atlas.
3. `computeIsosurface`, its serve and its client, the manifest's `molstar.workers`, one built worker started by a test.
4. the volume's counted texture, taken by direct volumes.
5. the image's texture source, the builder's hook, the slice from the texture, in both shader
   languages.
6. the slab, in the shaders and the CPU image: `mean`, `max`, `min`; by slices and by Å.

The draft was reviewed by a fresh agent before items 4 to 6: its table "What the pieces need" comes of that, each a hole
found in the code. `volume-value` with `tryUseGpu` off is a test.

**Measure, and write into the draft in place of its estimates**: a moved plane's CPU time at 256³ before and after; the
first slice's; the slab's GPU time at 1, 9 and 63 samples over a full canvas, the colour, pick and marking passes apart, (a timestamp query, or frames drawn in a
row), named with the machine. If 63 samples take more than 8 ms at 1600 × 1000 here, say so before the slab is closed.

**Proof**: as the draft's Tests. In grid mode a slab by slices equals the aggregate of the layers computed from the
array, exactly on the CPU and within the texture's precision on the GPU. The GPU slice against the CPU image of the same
plane, in the three modes, on one skewed grid.

**Saved states**: one written before these params loads, its slice unchanged but for its placement.

**How, where, checks, stop, report**: as in [canvas.md](canvas.md).
