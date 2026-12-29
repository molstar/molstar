# CELLS: a copy's cell once a list, off the store

An object culled on the GPU has a word a copy, the cell it is in and a bit whether the first phase drew it: 360 MB for
the full cell's three layers. And a box a cell its cells are built with (28 B), kept for nothing after: 89 MB.

## The design

- **The boxes are scratch** (`getScratchBuffer`): let go a while after the last build. A builder's own, not one for all:
  a frame's builds are cleared together before their pass.
- **The cells are held with the poses** (`PoseHolder.holdCells`, `pose-sets.ts`), a word a slot, by one grid for the
  objects of the set. The grid is the first object's, its cells for as many copies as the list has.
- **The first object to hold a part puts its copies into cells, the others read them** and grow boxes of their own by
  their own spheres. Why not each its own by the same grid: a cell is found by a sphere's center, a kind's may be
  another (sticks, a surface), and two objects writing two cells for one copy would miss it.
- **An object's drawn bit is in the shared word**, one of the eight above the cell's 24, written where it changed. An
  object keeps its cells' spheres and levels alone. A ninth object has cells of its own.
- **An object with less than a fourth of its list's copies has cells of its own**, by instance, as before: it would test
  a million cells for a few copies, and hold 21 MB of spheres and levels for them.
- A grid that no longer serves (`isGridAlike`: the list moved elsewhere): new cells for who asks, the others keep theirs
  till they lay out again. The set grown: the cells copied; made smaller, its slots moved: let go, built again.

## Cost

By slot the kernel looks for a copy's segment before its cell, for the copies of culled cells too. The full cell off the
store, ms a frame, close / whole, 14.6 / 16.6 before:

| Build                                                       | close | whole |
| ----------------------------------------------------------- | ----- | ----- |
| the drawn bits in a buffer of the object's (an atomic each) | 15.8  | 17.8  |
| that alone, cells of their own                              | 15.2  | 17.4  |
| the drawn bits in the shared word                           | 15.1  | 17.0  |
| and a workgroup's row with its segment's slot delta         | 14.8  | 16.8  |

Against the committed state (both steps, close / whole): the cell 14.6 / 16.6 -> 14.8 / 16.8, `MG_1184` 7.3 / 3.0 ->
7.4 / 3.1, `isg_mature` 24.2 / 1.8 -> 24.1 / 1.8; on the store as before.

## Measured

The full cell off the store, whole (MB): 3,003 -> 2,705, the peak 3,088 -> 2,910. Cells 360 -> 123, their boxes 89 -> 0,
spheres 51 -> 69 and levels 13 -> 17 (the shared grid has as many cells as the list needs, for each layer).

## Review

Two faults, each with a test that fails without its fix, neither seen in the packs:

- A set made smaller let its objects' cells go, but told those whose slots had not moved to bind them: the next cull
  threw. Kept now, copied, where no slot moved.
- An object laid out twice in one submission wrote no cells (the second build's inputs, "all there", are written ahead
  of the first's commands): worse culled for good, no copy missing. It writes its own again till they are submitted
  (`ComputeContext.submitCount`), the others that read them told.

Left: a part an object wrote in a submission and let go of in the same one stays unwritten for the others, till they lay
out again (culled worse, none missing).
