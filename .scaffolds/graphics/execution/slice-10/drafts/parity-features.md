# PARITY: features on and off the page store

One sheet of 36 copies (three targets of sites with a trace) drawn both ways on WebGPU, one setting at a time, the
images compared (a pixel differs by more than 16 of 255), levels of detail off so that a setting's own difference shows;
spacefill, cartoon and Gaussian surface, molecular and blob surfaces for a few.

## Gaps, fixed

| Gap on the store | Cause | Fix | Proven by |
| --- | --- | --- | --- |
| A loci's layers without effect in a list drawn whole | the loci's list is not the store's own object | both lists taken (`forEachStoreRun`) | `webgpu-particle-store-parity`, fails without it |
| No caps where a surface is cut | kept by a segment's sphere: a store member's is its geometry's, not its copies' | every copy drawn marked and filled, the second phase's with its part | the same |
| Geometry export writes nothing | `getMergedMembers` gave none for an object with a `source` | its copies written out when asked for (`paged-members.ts`); the exporter reads layers by instance | the same: faces, colors, places as off the store (a list, a slot list, one with templates; spheres, tubes, a surface) |
| The bounding sphere helper shows no copies' spheres | the same | the same, while copies' spheres are shown | the same |
| Clip ghosts' lists stale where another object changes the store's level count | their key lacked it | in the key | the code: not reproduced |

Caps' cost, `yeast_atoms_3x3x3`, Gaussian surface close, finished frames (ms, two runs): on the store 5.8, 5.4 with them
and 5.5, 5.2 without; off it 26.1, 25.1 and 4.5, 4.5 (CPU 5 to 6 ms of it, the rest not diagnosed).

## Fixed: surfaces on the store drawn too large, run by run

`yeast_atoms_3x3x3`, Gaussian surface on the store, one camera, settled: target 3209's near copy drawn 1.05 to 1.17
times too large about its center, by the run (18 % of the pixels compared between two runs); against spacefill none of 13
runs is right. The build before the fixes above does it too; off the store it is right.

- **Cause**: a sync that replaces a member's geometry or changes an instance count (`merged.ts`, `syncMembers`:
  `relayoutSourceInstances`) writes the segment rows of the replaced members alone, then takes every read member's
  levels as seen (`snapshotAll`). A member whose levels alone changed in that sync keeps the row it had: its page
  tables' bases (`LodLevelsValue.isoBases`) of levels before, its draw records the new ones. The vertices of a finer
  surface are then read by a coarser one's box.
- **Seen**: the row's bases 0 at all levels, the levels' 346, 346, 50, 0; the records the new ones.
- **Fix**: the rows of every read member whose levels, sites, table or sphere changed are written in such a sync
  (`addChangedSegmentRows`); a row written is uploaded and its sphere written also where bounds changed without a
  geometry replaced (by the code alone, not seen).
- **Proven**: `merged-source.test.ts`, fails without it; in the viewer 12 of 12 runs alike, as spacefill.

## Review of the fixes

- Fixed: a list with templates exported other colors than drawn where a theme goes by index (now the store's texels);
  the members kept past a finer surface made or let go; the bounding sphere helper read the members in every frame, and
  threw where a list is too large to write out; a layer of another list's loci was exported though not drawn. The export
  tests of slot lists and lists with templates compared the store with itself: now with the flat list off it.
- Not a defect: the near plane's caps draw every copy in view on the store; measured close up, within 0.3 ms a frame.
- Fixed: a surface let go while its merged object is exported was left out of the file: the exporter holds an object's
  surfaces till they are read (`ArenaSurface.hold`), reads their data written on the GPU first (a writer let go reads
  as zeros: black), and warns where a surface has nothing to read.
- Fixed, older: off the store a list of GPU surfaces drawn in levels was exported as its octahedra (its members'
  own geometry; 128 faces for 16 copies): now the finest surface made of each target (`MergedWants.finestValues`), as
  on the store.
- Fixed: objects gone, made anew or with levels let go while others are exported were left out or mixed (what makes a
  geometry anew writes into the same arrays): the values of all are copied before the first wait
  (`MeshExporter.addAll`, both exports use it), their data and textures on the GPU read then, their arena surfaces
  held till each is written. A surface in the arena extracted again meanwhile is written as it is at its turn. The
  copies of all of a store's objects are so on the CPU at once, twice for a moment.
- Open: room freed by a held surface is not told (`roomMade`): a level waiting for it is made at the next view told.
- The caps of copies only the second cull phase finds: tested (a jump past a wall), failing without the fix;
  that the second phase draws them, by a frame without it.
- The ghost lists' key: no test, none fails without it through the representation. A share with more levels has its
  records' buffer made again, whose id the key has; one with fewer comes of objects made again; an object without
  members stays, its levels counted. Kept as a guard.

## Inherent

- **Spacefill's level by copy on the store, by sphere off it** (levels-of-detail.md): copies at a level's start differ by
  a few pixels of a sphere (1,152 of 17,650 pixels in one view, all copies near one).
- **Surfaces' pixels at edges**: 0.1 to 0.8 % with levels, their ranges by copy on the store.

## The same

Colors (entity, index, uniform, by element near), opacity, emissive, material, shading modes, interior color but for the
caps, clipping by pixel and instance, clip ghosts, distance range by copy and fragment, size factor, sphere meshes, CPU
surfaces, transform and preview, highlight, select, hidden, picking (one grid of 256 points), occlusion, outline, shadow,
orthographic.

## Not compared

Lists with templates (but for their export), trajectories, shapes and volumes (volumes are drawn off the store), wiggle, illumination, stereo.
