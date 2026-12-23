# PARITY: the store's draw calls for spheres and tubes

The goal: Banded close up on the page store issues no more draw calls than off the store, and the count stays bounded as
the number of targets grows. The surfaces' classes (`parity-classes.md`, committed) left spacefill and cartoon at a draw
a member and level.

## Measured

`yeast_atoms_3x3x3` (3,216 targets, 196k copies), Banded (spacefill near, cartoon middle, Gaussian far), the close view,
turning, multisampling off; draw calls of every kind a frame, median of 9:

| Layer           | Off the store | On the store |
| --------------- | ------------- | ------------ |
| Banded          | 1,882         | 47,922       |
| spacefill alone | 34            | 23,172       |
| cartoon alone   | 618           | 23,194       |
| Gaussian alone  | 1,578         | 1,802        |

## Why off the store issues so few

Off the store these layers are culled on the CPU, a copy at a time: `gpuCulling: 'auto'` culls on the GPU only from
`max(50k, 30 × members × levels)` instances (`geo/geometry/base.ts`, `resolveGpuCulling`; `repr/merged.ts`,
`resolveMergedCulling`), because the GPU path draws a record a member and level every frame. Cartoon (about 5 levels):
480k needed, 196k here, CPU. Spacefill: the sphere raster on the GPU (`rasterOnly`), the rest on the CPU. The CPU's cull
(frustum, level, the last frame's depth pyramid) draws a member and level only where a copy passes: inside a dense cell
almost none. The 584 and 34 are those draws (counted with the indirect ones, `drawInstancedBase`).

Prediction is no tighter off the store (a member's sphere over all its copies); the store's is looser still (the union
of page boxes). The store is GPU-only (`particle-store.md` §2): it is always in the regime the policy avoids, and close
up every member is predicted at every level. The raster on the store takes no member out of its records either: its
test needs the member's sphere wholly past the raster's near plane, and the camera is inside it.

So the store needs a draw shape bounded independently of the member count.

## A. Classes for items: one draw a level and class

Reuses the committed class machinery: the class bits in the stage row, class regions, the stage's own region counted
for the wants, class lists in both phases.

- **Classes cover every count**, up to the object's largest member: no record of its own for a large member (that would
  leave the near levels, atoms close up, a draw a member). The top class capped at the largest member (the shared item
  indices are sized to it).
- **Spheres:** a stage's class by its items at its level, `ceil(items / stride)`. The vertex stage, under a define
  (`dItemClasses`): `item = segmentItem + (vertexIndex / 6) × stride` with base vertex 0, a local item past the count
  returned early (as `mesh.wgsl.ts` for classes). Needs the member's item count once in `tSegment` (texel 3 is full: a
  free component or a 13th texel, `SegmentTexels`). Picking unchanged (the group local to the member).
- **Tubes:** a member's points are the same at every level: its class by its point count alone, the same at every level;
  the octahedron level one item for every member, one class. The vertex stage: `item = segmentItem + vertexIndex /
  TubeItemIds` (neighbours `item ± 1`, `farTo` relative to it); the merge writes `segmentItem` for tubes too (today for
  spheres and points).
- **Records:** indexed (`drawIndexedIndirect`, 5 words): index count the class's items × the level pattern's length,
  base vertex 0, instances the class region's. The class record layout and the args kernel branch on indexed or not.
- **Index buffers:** tube indices are a pattern a point (about 3k indices at the finest grid): a class of 2,048 points
  about 25 MB a pattern. Capped by the largest member; to watch.
- **Ghost:** the clip ghost's lists a member each (`getGhostList`): classed too, or the count unbounded with a clip.
- **The raster's blocks** stay a member each, drawn only where the raster does not draw.
- **Bindings:** no new storage buffer (the count in the `tSegment` texture, the class region through the culled
  indices); the store's sphere and tube programs counted with copies' own layers on (`getStorageBufferCount`).
- **Bound:** levels (≤ 8) × 9 classes × 2 phases an object, about 150; Banded's spacefill and cartoon a few hundred
  together.
- **Off the store:** not needed for this pack (CPU-culled); the follow-on step below.
- **Risks:** vertex work up to 2× on rounded classes (quads cheap; tubes at the finest grids to measure); the indexed
  class records; the index-buffer size.

## A2. The off-store port (a follow-on step)

After the store's: the GPU culler off the store (`cell-cull.ts`, `merged-culler.ts`) has class regions and class draws
for surfaces already; items the same way (classes by item count, indexed class records, class lists a level), the vertex
side shared with the store's from the start (`dItemClasses`, the segment's item count and first item). Then the auto
policy measured again (`resolveGpuCulling`: its threshold set by a draw a member and level every frame, which classes
bound): more objects culled on the GPU, the CPU's per-copy cull (about 10 ns a copy in frames whose view changed) saved.

## E. Chunks written on the GPU (the follow-up if A's tube waste is too costly)

The sphere raster's chunk expansion (`compute/sphere-raster.ts`: slot, first item, count, level, stride): one draw an
object and phase over GPU-written chunks, the vertex stage decoding chunk and lane, its level from the chunk. Bounded by
nothing but the object; waste at most a chunk's items less one a copy. A new impostor and tube vertex path.

## Not

- Tighter prediction (tiles, pages, bands): close up every type has copies at every distance; it bounds nothing.
- The raster alone for spacefill: it is not what makes off the store cheap.
- Compacting the records on the GPU: each call is still encoded on the CPU; `multiDrawIndirectCount` is not portable.

## Done when

- Banded close on `yeast_atoms_3x3x3` on the store: draw calls a frame at most off the store's (about 1,900), its
  spacefill and cartoon a few hundred; frame time within 1.5× of off the store; the same image by eye.
- GPU tests on the store: spheres and tubes drawn by class the same image as without; with a clip ghost; with copies'
  own layers (the bindings).
