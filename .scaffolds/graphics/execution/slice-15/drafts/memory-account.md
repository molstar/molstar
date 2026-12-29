# Where the memory goes now

The full yeast cell (31.5 M copies, 5,639 targets, a pack of 737 MB), whole view, three layers, at rest, nothing marked.
MB of 2^20 bytes, by `scripts/memory-use.mjs` with counters added for the data pages' layers, the arrays' makers and the
heap's (a build of its own).

## The GPU

| | Off the store, 2705 | On it, 3828 | What |
| --- | --- | --- | --- |
| Positions and rotations | 1094 | 1668 | off: 36 B a copy; on: 32 B composed (963) and as stored (705) |
| Lists of copies to draw | 491 | 1110 | off: 4 B a copy a layer at least; on: 8 B a slot, first rooms and to spare |
| What finds the copies in view | 223 | 316 | off: cells (123, 69, 17); on: three layers' tables of 80 |
| Atoms: places, sizes, types | 256 | 223 | 8 B an atom of a target |
| Cartoon frames | 111 | 112 | |
| Surfaces | 181 | 132 | with room their pages grew by |
| Colors an atom, a residue | 124 | 125 | three layers' |
| Marks | 90 | 0 | off: a byte a copy a layer, made at once; on: made at the first mark |
| The canvas and text | 92 | 91 | 41 of it the glyphs' texture, for the scale bar |
| The rest | 43 | 51 | pages' free room, uniforms, headers |

## The page

| | Off, 1405 and 448 | On, 2400 and 513 |
| --- | --- | --- |
| The pack's bytes | 737 | 737 |
| Copies in the store's order: places, order, others | 0 | 412 |
| The store's pages (runs, extras, a page's members) | 0 | 364 |
| 0, 1, 2, ... for each copy (`getSharedSerial`) | 171 | 120 |
| Colors | 112 | 112 |
| Cartoon frames, also on the GPU | 111 | 111 |
| Marks | 87 | 0 |
| Atoms: order, sizes | 73 | 73 |
| The glyphs, also on the GPU | 41 | 41 |
| Small ones, the rest | 73 | 430 |
| Objects | 448 | 513 |

The objects are about 17,000 sets of values, one a target a layer, no kind of them over 10 %.

## Held without need, or so it looks

- Off the store, marks where nothing is marked: 90 on the GPU, 87 in the page. The store makes its own at the first.
  Since built off it too (`marks-off-store.md`): the cell then 2,615 and 1,328.
- The store's tables, one a layer: 240 on the GPU, 364 in the page. Compared since, the same in all (below), and built
  smaller and once for the layers (`page-blocks.md`): the cell then 3,386 and 2,070.
- The array of 0, 1, 2, ...: 171 off, 120 on. Since not made (below): the cell then 1,157 and 1,950 in the page.
- The glyphs' texture: 41 and 41, for any scene, a single structure too.

## The store's tables, compared

Read out of the running viewer, page by page and particle by particle (member and scale), three layers each of the cell,
the slab, `MG_1184` and `isg_mature`: the same in all layers of all four, no scale but 1. A layer's differ where it
draws no kind of a target (left out of its runs), or scales by radii: none of these packs.

A layer's for the cell: 1.51 M runs of 16 B and 5.15 M particles listed by themselves of 8 B (pages of more than a run
in eight particles, 1,311 of 5,639), 62 MB in room for 77, on the GPU and again in the page. Beside them in the page
the members of each block (17.5) and of each page (about 26).

Two ways to less (MB, the cell's three layers, computed from the counts above and today's room):

| | GPU | Page | A single layer |
| --- | --- | --- | --- |
| Held once for the layers | 155 | 155, 242 with the members' lists | nothing |
| Smaller: a run 4 B, a particle listed 2 B | 174 | 174 | 58 and 58 |

- **Smaller**: a run's first (13 bits) and member in a word, its end the next one's first, what no member has a run of
  none; a particle's member 16 bits (one value for none: a store's most members one less); scales beside them only for
  a page that has any (coarse samples, radii). Where: what writes a page (`page-store.ts`), the cull's lookup
  (`membershipOf`, `keyRow`, `keyRegion`), what lists a page's members and its largest scale. No lifetimes, no case for
  layers that differ.
- **Held once**: ranges of other sizes in a buffer the layers share, told apart by a page's content and by what a layer
  leaves out, kept while a layer is a version behind; a storage buffer more, or the values' one with two kinds in it.
- Both: 39 more than smaller alone.

Taken: both (the author), as blocks in the values' buffer, which made each page's values as large as its particles too:
442 MB in all, no slower (`page-blocks.md`).

## The text glyphs

Left (the author: "Glyphs are shared so that should be fine"): 41 MB on the GPU and in the page, one texture for all
text, so a scene's labels add nothing to it.

## The counting array

Who made it, each growth logged on the cell: on the store the tiles' lists alone (a tile's `keys`, views of one array
of all 31.46 M particles, 120 MB); off it the merged object of 31.29 M copies (`aInstance`, 119 MB) and the smaller
arrays from before it grew, still held by the objects made then (52 MB). No tile was read as a list off the store.

Nobody read it: the culler's data writes a serial order as runs, WebGPU's draws take the copies from the culled poses.
Only a test of the array's buffer told that it is serial, so the array had to be there to say so.

Built, no setting and no new state:

- A tile's list carries its first key (`ParticleList.firstKey`, read by `Particle.getKey`), not a key a particle. A
  pack's tile read by range (`pack-stream.ts`) the same: it filled an array of its own.
- An object's instances in their own order are a box that says so (`gl/serial-instances.ts`) and makes the array where
  its value is read: WebGL's instance data, a vertex input, a grid being built. The test of the buffer is gone.

The page, whole view: off the store 1,328 to 1,157, on it 2,070 to 1,950; the GPU's the same (2,615; 3,386 and 3,402, as
between two runs). The array is not made on either path (logged again). Frames the same, close and whole, both paths
(14.8 and 16.7 ms off, 8.8 and 16.1 on); the load the same (11.3 s to the levels made, two orders of the builds: the
runs drift by up to 0.6 s one after another).

Review: nothing broken (6,000 random layouts and 1,600 updates of merged objects the same as before).
