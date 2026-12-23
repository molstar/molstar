# No copy missing where a region of the store has no room

**A taken and built** (`particle-store.md` §2). Settled: the first run's marks are the second's again, its cursors set
back; the second phase moves the regions without room alone, past the first's slots; the raster's chunks have room for
the indices' slots at their least. Not covered: a dropped copy group's fallback past a room.

**The defect.** A region (a member's at a level, its raster's, a class's) starts with room for a sixteenth of its
instances (512 at the least). The cull writes none past it (`writeIndex`), and the room grows once the counts are read
back. Every kind is concerned, not the raster alone. Reproduced: a first frame of 4,000 copies of one target, 2,048
raster slots, covers 3,118 pixels of the 9,073 it does once grown.

**A. Laid out again on the GPU in the same frame (recommended).** After a cull, a kernel compares the counts with the
rooms. Where one overflowed it lays the regions out again by the counts (a prefix sum, within the indices' room), and an
indirect dispatch runs the cull once more into them; none overflowed: no groups dispatched.

- For: every copy at its own level, no slots held for copies no view draws; the lists with templates too.
- Cost: a second cull in frames that overflow. The indices' total still bounds it: a view of more than that falls short
  as now, so the total needs a margin.
- To settle: the frame slots and the marks of the first run set back; the second phase; the ghost; the raster's chunks,
  their least by the CPU's rooms (`rasterRoom`), a frame behind the GPU's.

**B. Into the coarsest level's region, as off the store.** Its room every instance's.

- For: smaller, the kernel's write alone; the frame drawn coarser until the rooms have grown.
- Cost: 8 bytes an instance and region, held always: by count about 0.25 GB for the full yeast cell's 31.5 M, 0.13
  more for its raster's 16.1 M, on a card it already fills. Not possible for a grid of 1.9 G instances (past the
  buffer limit), which keeps the defect.
