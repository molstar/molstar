# Merged members without whole values

Status: done (the six mergeable types split, the merged visual's template, the tests, the benchmarks); a redesign of
the values open (Questions). Follows [merged-render-objects.md](merged-render-objects.md) (the costs per member) and
[merged-arena-surfaces.md](merged-arena-surfaces.md) step 8 (the NPC's build).

## Why

A units merged visual makes every member's values whole (`createSegment`: the type's `createValues`), picks its part,
and keeps its record (`MergeRecordKeys`, `MergeSegmentKeys`: its own cells, the part's shared values its prototype).
The rest is dropped, unless the member founds a part.

- A mesh's values: 142 cells, its record 40. The 102 dropped: the props' defines and uniforms (alpha, material, clip,
  level of detail, lighting and shading flags, bump, interior, animation), the colors' (`uColor`, the palette, the color
  type and define), the layers' (each one's define, type, strength and grid cells), the transform's (`matrix`, `poses`),
  `dGeometryType`.
- Node, 20 k members of an empty mesh: whole values 19.7 KB retained and 23-28 µs each, the record (its cells included)
  8.5 KB; 40 cells alone 5.7 KB and 3 µs.
- The NPC (94 k members, `merging/npc-molecular-surface-res3-*`, a CPU and a heap profile): the values about 1.4 s and
  2.9 GB allocated of its 7.6 s build (and of its GC), the largest cost per member left outside the surfaces. At 100 k
  units (the target of [many-units.md](many-units.md)) as much again per 100 k.

## Today

- `createSegment`: `createValues` whole; `processValues` (smoothing per vertex); `applyStateTo` (the transform, the
  layers of the visual's state where it has any); `getPart` (`sharesMergeKey`); the record.
- The merge key reads every define, `colorType`, `uInstanceGranularity`, `uLod`, `lodLevels` and the arena: of these the
  props give most defines, the member its colors' type and define, its layers' defines (written by `applyStateTo`),
  `dVaryingGroup`, `uInstanceGranularity` (by its counts), `lodLevels` and the arena.
- The writers before the pick write cells that are not record keys (`dOverpaint`, `overpaintType`, `dOverpaintType`,
  `colorType`, `dColorType`, `uColorIndexType`, a layer's grid): they must be the member's own, or the writes of one
  member would be every member's (and pick its part by another's).
- A part's shared values are its founding member's values: updated per part later (`updateValues` on a props change),
  so their cells are the part's own.

## Design

Each mergeable type's `createValues` (mesh, texture mesh, spheres, cylinders, lines, points) composed of two parts, no
logic written twice:

- **Prop values** (`createPropValues(props)`): the cells from the props alone (`BaseGeometry`'s alpha, picking, overlay,
  occlusion, material, clip, `uLod`, `dLodFade`, `aVertex`; the type's flags, bump, depth offset, screen size; interior;
  animation; `dGeometryType`), about 46 of a mesh's 142, and the empty layers' cells beside their textures (define,
  type, type define, strength, grid: about 30). The same for every member of a visual with these props.
- **Member values** (`createMemberValues(geometry, transform, locationIt, theme, props)`): the rest (geometry buffers,
  counts, bounds, colors, sizes, markers, the layers' textures, the transform, `uInstanceGranularity`, `meta`). Those
  that read props too are tagged by the type (`MemberPropKeys`: `uInstanceGranularity` by `instanceGranularity`, sizes
  by the size factor, lines' and points' widths).
- `createValues` the two together, as today for every other caller.

A units merged visual keeps the prop values of its props (its template, made again when its props change). A new
segment's values are its member values over the template (its prototype):

- `applyStateTo` makes a layer's cells the member's own (fresh empty ones) before it writes that layer; smoothing
  writes colors and layer textures, the member's.
- `getPart` compares them (`sharesMergeKey`, the define keys own and inherited: `for…in`; the records' fallback by
  strings stays for records only).
- Joins a part: its record as today; the member values dropped (the prop and empty-layer cells never made).
- Founds a part (a few a visual): flattened over fresh prop values (`Object.assign(createPropValues(props), member)`),
  so the part's shared cells are its own, not the template's (every part's).

Saved per member: about 76 of the 102 dropped cells and the large object; kept: the colors' uniforms and type cells and
the transform's (written before the pick, or read by the merge key).

## Decisions

1. **The split by what the cells come from**, not by what the record keeps: the prop part is the same for all members
   of a visual by construction, so sharing it changes no member's merge key; a split by record keys would share cells
   the writers write.
2. **Layers owned on write** (`applyStateTo`), not made with every member: most members of a large structure have no
   layers; the writers before the pick are few (the visual's state).
3. **A part founded from fresh prop values**: the template is every member's, a part's shared values are updated alone.
4. **Member cells that read props tagged** (`MemberPropKeys`), not found by reading each type: the split is then
   checked by a test (below), and a props update knows which member cells to make again per record.
5. **A builder's `processValues` checked after it runs**, not given whole values: it may write any cell per segment (a
   define its geometry decides); the template's cells' versions compared after it (`keepTemplate`), a written cell
   moved to the member and the template's made again. Not a proxy that owns a cell on read: smoothing reads the values
   often (10 k members smoothed: 0.71 → 0.98 s by a proxy, 0.73 s by the check).

## Alternatives

- **A member key from the inputs that differ between members** (layers, colors' type, geometry, arena), its record
  made directly: the least work per member, but the key lists every such input by hand; a define written per member
  and missed there merges members that differ, silently. Rejected.
- **The colors' and transform's non-record cells in the template too**: written before the pick (smoothing, the
  transform writers) and read by the merge key (`colorType`); only where the measurement after this leaves them
  significant.

## Questions

- Long term: this split is local to the merged visual's build. Whole values per object (about 150 cells, each a
  `ValueCell` of its own) and the cell model itself scale poorly with many objects; a redesign of the values and value
  cells (shared prop state, members as rows of a table) would make the template, `MemberPropKeys` and `keepTemplate`
  unnecessary. Open, not planned.

- Writes through member values to a template cell (a writer missed by decision 2) land in every member: answered for
  meshes by a test (`units-merged-visual.test.ts`: every layer kind, smoothing and the transform written on new
  members, the template's cell versions kept; it fails without `ownLayerCells`).
- Update paths (props, theme, a layer changed later) read and write records and shared values, never member values:
  the merged tests pass for meshes unchanged; to confirm per type at step 2.

## Steps

1. **Meshes** (done): `Mesh.Utils.createMemberValues`, `createTemplateValues`, `MemberPropKeys`; the layers' empty
   cells split (`createEmptyLayersMember`, `createEmptyLayersShared`, `ownLayerCells`); the merged visual's template,
   member values, layers owned on write, founding parts flattened; `sharesMergeKey` with inherited keys (the
   template's define keys counted once a template). Tests: the split per type (`member-values.test.ts`: the whole
   values apart, every prop changed against the tags), the writers leave the template (every layer, smoothing, the
   transform), `sharesMergeKey` over a template against the plain values' keys. The NPC
   (`merging/npc-molecular-surface-res3-*`): 7.6 → 7.2 s (auto), 8.6 → 8.2 s (CPU); allocated 10.8 → 7.5 GB,
   `createSegment`'s 4.9 → 1.9 GB and 2.9 → 1.65 s (profiled).
2. **The other types' split** (done: texture meshes, the arena's cells the member's; spheres, the size factor's and
   levels' cells the geometry's, the site colors a record's; cylinders, the padding; lines, the arena's cells and
   `meta`; points, the levels; `uLodStride` the template's): each its
   `createMemberValues`, `createTemplateValues` and `MemberPropKeys`, added to `member-values.test.ts` (a geometry
   each make, two groups: every tag read by a prop, none stale); the merged visual needs nothing more (a type without
   them made whole, as today). Measured against the values before the split (`merging/*`, one session):
   `units-1000-spacefill-merged` 72 → 37 ms; the NPC 9.2 → 7.5 s (auto), 10.6 → 8.7 s (CPU);
   `chains-*-molecular-surface-*` unchanged (their surfaces' fields the build).
3. **Benchmarks** (done): `merging/3j3q-*` (1356 units) unchanged, builds and frames (too few members for their
   values to weigh); the gains are where members are many (above: the NPC, `units-1000-spacefill-merged`).

## Not in scope

- The record's own cells (40 a mesh member): what a merged object reads.
- The update paths (step 2's question).
