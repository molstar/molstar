# Plan: Geometries in the vertex arena as one concept

## Status

- **Done**: `ArenaSurface`, held by the texture mesh and the lines, geo-export through it, one visual flag. Follows
  [gpu-surface-buffers.md](gpu-surface-buffers.md) (the vertex arena) and
  [gpu-isosurface-lines.md](gpu-isosurface-lines.md) (lines in the arena). WebGPU only; the WebGL paths (`TextureMesh`
  textures, `Lines` from `lineData`) do not change.

## Why

A surface in the vertex arena (`extractArenaIsosurface`: a page table, the arena's vertex buffers, draw arguments, a
count read back) is a mode bolted onto two geometries, each with its own copy:

| What                          | `TextureMesh`                                              | `Lines`                                         |
| ----------------------------- | ---------------------------------------------------------- | ----------------------------------------------- |
| the mode and buffers          | `isoChunks`, `isoTable`, `isoVertices` cells               | the same three, plus `isoGroupCount`            |
| the surface kept for reuse    | `DoubleBuffer.getChunks`/`setChunks` (next to its textures) | `chunks: ChunkedSurfaceHolder`                  |
| create, bind, counts          | `createFromArena`, `bindChunkedTable`, `setDrawnVertexCount` | `createFromArena`, `bindChunkedTable`, `setDrawnVertexCount`, `setLineCount` |
| lifecycle state               | `meta.readVertexCount`, `chunkByteCount`, `extracted`, `reextracted` | the same four                          |
| readback for positions        | `prepare` → `readVertexData` (`meta.vertexData`)            | `prepare` (`meta.vertexData`, another shape)    |
| branches in the utils         | `create` resets the mode                                    | `create`, bounding sphere, transform, position iterator, group count (`geometry.ts`) |

Around them: `ArenaGeometry` adapters per geometry in `compute-isosurface.ts` (`TextureMeshArena`, `LinesArena`);
geo-export reads both again on its own (`addTextureMesh`, `MeshExporter.getLines`); color smoothing reads the arena
from the render values (`getChunks` of `color-smoothing.ts`); the visuals declare the mode twice (`signatureDefines:
() => ({ dIsoArena: [true] })` and the units builder's `merges: false`); `getMergedSignature` and `canMergeValues`
test `dIsoArena`.

## Design

- **`ArenaSurface`** (`geo/geometry/arena-surface.ts`), one object a geometry holds (`readonly arena: ArenaSurface`),
  of a primitive (`'triangles'`, `'lines'`). It owns what the two geometries copy now:
  - the render cells, created once and handed to the values as they are: `active` (`dIsoArena`), `table`
    (`sIsoTable`), `vertices` (`sIsoVertices`), `drawIndirect`;
  - the surface kept for reuse and its context (`ChunkedSurfaceHolder` folded in: `get(graphics)`, `bind(surface,
    compute)` with the arena-grow subscription, `destroy()` returning the pages);
  - the lifecycle state now in `meta`: the count read back, the bytes, `extracted`, the re-extraction handlers, the
    group count;
  - the readback, once for every user: `read(compute)` (positions, normals, groups per item end, by primitive:
    `readArenaVertices`, with each end's index in the surface), cached for the position iterator
    (`prepare(request, graphics)`), used by geo-export and the iterators of both geometries: lines' by item end (their
    data by end), a texture mesh's by its vertices' index in the surface (`localPositions`, `vertexCapacity` of them),
    as its shader reads data by vertex (`isoLocalIndex`).
- **The geometries keep only what differs**: their counts in their own units (`vertexCount` and 3 a triangle,
  `lineCount` and 6 a line) and the switch between their CPU or texture data and the arena (`arena.active`). Their
  utils branch once, on `arena.active`, to the arena's bounding sphere, group count and positions. Drawn from the
  arena of another context (a restore, a backend switch) they are not compatible with the new one
  (`GeometryUtils.isCompatible`): made again, also where a merged visual's rebuild keeps its segments' geometries.
- **`computeArenaIsosurface`** takes the geometry's `ArenaSurface` and two count accessors instead of the seven-member
  `ArenaGeometry` adapter: `getChunks`, `createFromArena`'s arena half, `bindChunkedTable` and `setDrawnCount` are the
  arena's own.
- **One visual flag for the mode**: the builders' `arena: true` (complex and units) implies the signature define
  (`dIsoArena: [true]`) and, of units, no merged visual tried (today's `merges: false`). `getMergedSignature` and
  `canMergeValues` keep their `dIsoArena` test: it is about values (a geometry switched to WebGL draws merged again).
- **Geo-export and color smoothing** take the arena from the render values, through one helper
  (`ArenaSurface.fromValues`): the values' `meta` is the geometry's, which holds the arena as `meta.arena`; so they
  don't need the geometry. The renderables' byte counts read `meta.arena.byteCount` by its shape (`gl/` does not
  import the geometry layer).

## Decisions

1. **An object the geometries hold, not a geometry kind of its own.** A kind (`arena-surface` with a primitive) would
   take every branch out of `TextureMesh` and `Lines`, but needs its own render object kind, a renderable whose schema
   is the union of the mesh's and the lines' (or two kinds again), its utils, units and complex visuals, and the
   themes, picking and params duplicated from mesh and lines; the WebGL fallback would switch geometry kinds, so a
   visual changes kind with the backend. The object keeps one kind per primitive and one place per concern.
2. **The texture mesh's WebGL textures stay in `TextureMesh`** (`DoubleBuffer` without the chunks): the arena is not
   a second texture source but a replacement of them, held beside.
3. **The readback cached in the arena, not in each geometry's `meta`**: one shape for both (per item end, as the data
   vertices are), the texture mesh's normals included; `meta.vertexData` of the texture mesh's textures (WebGL) stays
   its own.
4. **No change to the shaders, the page table or the kernels**: `iso_vertex_wgsl` is already shared; this is about
   the CPU side.
5. **Named `ArenaSurface`, for isosurfaces only**: the arena's layout is an isosurface's (positions quantized to the
   surface's box, octahedral normals, items of triangles or lines, sized by a count only the extraction knows). A CPU
   `Mesh` knows its size and uploads its buffers once: no use for the arena, not a goal.

## Steps

1. `ArenaSurface` (`geo/geometry/arena-surface.ts`) with the holder folded in, its readback and its test: done. The
   render cells (`active`, `table`, `vertices`, `drawIndirect`), `bind` of an extraction (the count and the read back
   dropped), `rebind` of a grown table, `setDrawnCount`, `deactivate` (the surface kept), `destroy`, the
   re-extraction handlers, `read` and `prepare`/`positions` (a read of an earlier extraction not kept),
   `fromValues`. Dawn test (`webgpu-arena-surface.test.ts`; the arena's first use creates its buffers and runs
   kernels, so no CPU stand-in): of triangles and lines, the cells as the extraction's, the count drawn directly,
   the ends read back as `readArenaVertices`', once; extracted again into the same surface, a read in flight not
   kept; the arena grown; deactivated and destroyed.
2. `Lines` onto it: done. `Lines.arena` (and `meta.arena`) in place of the `iso*` cells, `drawIndirect`, `chunks`,
   `isoGroupCount` and the lifecycle `meta` fields; `bindChunkedTable` and `setDrawnVertexCount` gone (the arena's
   `rebind`, `setDrawnCount`); the utils branch on `arena.active` (bounding sphere, group mapping and count,
   positions from `arena.positions`). `computeArenaIsosurface` drives the arena's lifecycle (`ArenaLifecycle`: the
   `ArenaSurface` itself of lines, a stand-in over `meta` of the texture mesh until step 3); geo-export's lines
   through `ArenaSurface.fromValues` and `read`. `prepare` takes the generation once the surface is final (a
   re-extraction of an outgrown upper bound before it settled dropped the read). The Dawn tests unchanged in what
   they check.
3. `TextureMesh` onto it: done. `TextureMesh.arena` (and `meta.arena`) in place of the `iso*` cells, `drawIndirect` and
   the lifecycle `meta` fields (`meta.vertexData` stays: the textures' readback); `DoubleBuffer` holds the textures
   only; `TextureMesh.destroy` (the textures and the pages) in place of `doubleBuffer.destroy()`; `create` no longer
   takes draw arguments (only `createFromArena` drew indirectly); `bindChunkedTable`, `setDrawnVertexCount`,
   `setReextractionHandler` and `ChunkedSurfaceHolder` (`chunked-surface.ts`) gone. `computeArenaIsosurface` drives
   `geometry.arena` of both kinds (no lifecycle stand-in), color smoothing registers its handlers on `meta.arena`.
   Geo-export's texture mesh through `ArenaSurface.fromValues` and `read` (step 4's readback; the textures' branch
   lost its dead indirect case). Tests: the texture-mesh ones read the arena's fields, unchanged in what they check.
4. The visuals' `arena: true`: done. A field of the units, complex and volume builders in place of the wireframes'
   `signatureDefines: () => ({ dIsoArena: [true] })` and the units builder's `merges: false` (gone): their
   signatures with `dIsoArena` (`getVisualSignatureDefines`), of units no merged visual tried.
5. A breaking-changes entry: none. The fields gone (`isoChunks`, `isoTable`, `isoVertices`, `drawIndirect`,
   `bindChunkedTable`, `setDrawnVertexCount`, `setReextractionHandler`, the lifecycle `meta`) were v6 additions;
   `DoubleBuffer.destroy` still destroys the textures, as in v5.
