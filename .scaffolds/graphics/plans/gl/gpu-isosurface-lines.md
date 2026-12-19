# Plan: Isosurface wireframes on the GPU

## Status

- **Done**: the line table, the compute marching cubes' lines, `Lines` from the arena, the visuals, data per
  vertex. Follows
  [gpu-molecular-surface.md](gpu-molecular-surface.md) and [sparse-band-grid.md](sparse-band-grid.md) (the field in
  bricks, the compute marching cubes' `bricks` input) and [gpu-surface-buffers.md](gpu-surface-buffers.md) (the vertex
  arena). WebGPU only; WebGL keeps the CPU wireframe.

## Why

The wireframe visuals (molecular surface, Gaussian surface, volume isosurface, blob) build `Lines` on the CPU
(`computeMarchingCubesLines`) from a CPU field, while the same representations' surfaces are computed on the GPU on
WebGPU. Measured on 7qpd (CPU, Node, probe 1.4; the field banded):

| Resolution | Field   | Lines (bricks) | Lines   | `lineData` |
| ---------- | ------- | -------------- | ------- | ---------- |
| 1          | 0.69 s  | 36 ms          | 226 k   | 7 MB       |
| 0.5        | 0.99 s  | 156 ms         | 924 k   | 30 MB      |
| 0.25       | 2.9 s   | 678 ms         | 3.73 M  | 119 MB     |

The GPU surface of the same field takes 13–48 ms a frame at 1–0.25 Å (Chrome, RTX 4070 Ti), so a wireframe on the GPU plays
trajectories as the surface does, and keeps no CPU copy.

Nothing can draw lines a compute kernel writes today: `Lines` holds its lines on the CPU (`lineData`, 8 floats a line,
uploaded as the data texture `tLine`), and the compute marching cubes emit only triangles into the vertex arena.
Drawing the GPU mesh's triangle edges instead (a wireframe shading of the texture mesh) is not the same picture: the
lines marching cubes drop the edges inside the cubes and the doubled ones (`AllowedContours`) for a cleaner look, which
needs the cell's case, known only where the cell is processed. So the lines come from the marching cubes themselves.

## Design

- **The lines the CPU draws.** The CPU wireframe (`MarchingCubesLinesBuilder`, `AllowedContours`) is not every
  triangle edge: it is the triangles' edges on the cubes' faces (the surface cut by the grid's planes), each once: a
  cell draws its upper faces' segments, and its lower faces' only as the first cell along that axis (the edge filter).
  The GPU draws the same set: per cell the segments on its upper faces, and on its lower faces where it is the first
  cell of the grid along that axis. With bricks, a cell next to a skipped one (a corner outside the kept bricks) shares
  no crossed face with it (the bricks hold every corner of a crossed edge), so nothing is lost or doubled.
- **A line table** beside the triangle table (`getShared`): per case the segments as pairs of the cube edges their ends
  are on, and the face each is on (at most 2 a face, 12 a case), from `TriTable` and `AllowedContours` on the CPU once.
- **The compute marching cubes with `primitive: 'lines'`** (`extractArenaIsosurface`): the count pass counts a cell's
  segments (its case and whether it is first along an axis), the emit pass writes the vertices as now (one per crossed
  edge, the arena's 12 B) and each segment's two vertex indices into the surface's index pages, in a triangle's slot (3
  words, the third unused: the page layout, the allocation and the re-extraction unchanged). Normals are written as now
  (unused by lines). `isoDrawn` and the draw arguments count 6 vertices a line.
- **`Lines` drawn from the arena (WebGPU).** A GPU mode of `Lines`, as the texture mesh has: `isoChunks`, `isoTable`,
  `isoVertices`, `drawIndirect` cells and the arena's double buffer, `lineData` empty, `lineCount` an upper bound, the
  bounding sphere set (`setBoundingSphere`, from the grid). `LinesSchema` gains `dIsoArena` and the two storage
  buffers; `lines.wgsl` reads a line's ends through the page table (`iso_vertex_wgsl`: `isoPosition`,
  `isoPackedGroup`) instead of `tLine`, unindexed: 6 vertices a line (indirect draws of indexed geometry are not
  supported, `getDrawIndirect`), lines beyond the drawn count clipped. The group is the start vertex's (as the CPU's).
  The signatures precompile the `dIsoArena` variant (`signatures.ts`).
- **Data per vertex** (`'vertex'` color or size granularity, position-based themes): the vertices read back on request
  (`GeometryRequest` `positions`, `readArenaVertices`), as the texture mesh does; a line's vertex ids are its two
  ends' slots.
- **The visuals** choose as the surfaces do (`selectVisual`): the GPU lines where the surface would be on the GPU
  (`getGpuFallbackReason`: compute support, not floodfilled, not `includeParent`, not a small unit), else the CPU
  lines. The molecular surface's on its field in bricks (`computeMolecularSurfaceField`), the Gaussian surface's and
  the volume isosurface's on their GPU inputs (`buffer`, `texture`); the blob's stays on the CPU (no GPU field).

## Decisions

1. **A GPU mode of `Lines`, not a new geometry kind.** A kind (`texture-lines`, as `texture-mesh` is to `mesh`) would
   add a geometry, its utils, units and complex visuals, a render object kind and renderables on both backends; the
   mode keeps the lines visuals, params, themes, picking and the WebGL path, at the cost of an `isoChunks` branch in
   `Lines.Utils` (bounding sphere, position iterator, transform) and in `lines.wgsl`. Confirmed: merged render objects
   skip the mode (`canMergeValues`), level of detail is of points and spheres only.
2. **The CPU's line set, not every triangle edge**: the same picture on both backends and a test of equality with the
   CPU lines; every triangle edge would draw the cells' diagonals and each shared edge twice.
3. **Lines in triangle slots** (one word unused): no new page kind; 4 B a line wasted (the vertices dominate: 12 B a
   vertex, about one vertex a line).
4. **WebGPU only**: WebGL has no compute kernels; its wireframes stay on the CPU.

## Steps

1. **The line table and its test**: done. `getContourTable` (`gl/compute/marching-cubes/compute.ts`): per case the
   triangles' edges `AllowedContours` keeps, in the builder's order (`a | b << 4 | mask << 8`, at most 15); below level
   0 the ends swap (the triangles' winding does, and the start's group is the line's). Tested against
   `computeMarchingCubesLines` by a CPU emulation of the kernel (upper faces, lower ones at the grid's first cell): every
   single-cell case, a random field above and below 0, a banded SES field over the cells within kept bricks; the same
   lines, start and end.
2. **`extractArenaIsosurface` with `primitive: 'lines'`**: done. The count and emit kernels' `dPrimitive` define, the
   tables in `getShared` (`lines`: the segments per case and first axes, `case · 8 + first`; the contour table, padded
   with 0), the allocate kernel's `uItemVertices` (6 a line), `getIsosurfacePages` and the readback's count by
   primitive (about as many vertices a line as a triangle: a vertex is on 4 cube faces, a line on one with 2 ends).
   Dawn test (`webgpu-isosurface-lines.test.ts`): the lines of a sphere cut by the grid's lower faces, above and below
   level 0 (inverted), of `buffer` and `texture` inputs, and of a banded molecular surface field (`getCpuFieldBricks`,
   `bricks`), equal the CPU's start, end and group, within a quantization step. The CPU marching cubes took the lower
   end's id (`t < 0.5` with `t` ≤ 0); now the nearer end's, as the GPU's.
3. **`Lines` from the arena**: done. `Lines.createFromArena` (`isoChunks`, `isoTable`, `isoVertices`, `drawIndirect`,
   `lineData` empty, `lineCount` the upper bound, the counts in cells shared with the render values as the texture
   mesh's), the surface held by `ChunkedSurfaceHolder` (shared with `TextureMesh.DoubleBuffer`), its pages returned by
   `Lines.destroy`. `LinesSchema` `dIsoArena`, `sIsoTable`, `sIsoVertices`, `meta` (the byte count with the pages);
   `lines.wgsl` reads a line's ends through the page table (`isoItemSlot`), 6 vertices a line by `LineIndexPattern`,
   those beyond the drawn count clipped; the WebGPU render item draws an object with `drawIndirect` unindexed (no
   shared item indices). The extraction's lifecycle (reservation, re-extraction, the count read back, drawn directly
   after) shared: `computeArenaIsosurface` over the geometry, `computeTextureMeshIsosurface` and
   `computeLinesIsosurface`; `IsosurfaceTarget.primitive` passed to `extractArenaIsosurface`. Not merged
   (`canMergeValues`). The position iterator's positions read back on request (step 5). The signatures' `dIsoArena` variant is the visuals' (step 4: `visualDefines` of the GPU wireframes, not
   every lines object). Dawn test: the arena lines and the CPU lines of a sphere drawn and picked alike (a shape
   representation, the same bounds), extracted again into the same lines and pages, the arena grown (the vertices
   rebound); not merged.
4. **The visuals**: done. The molecular surface, Gaussian surface and volume isosurface wireframes on WebGPU, each on
   its surface's GPU input (the field in bricks, with the CPU field in bricks where the GPU can't compute it; the 3d
   density; the volume values) and selected by its surface's reasons with the lines kernels (`useMolecularSurfaceGpu`,
   `useGaussianSurfaceGpu`, `'lines'`; WebGL's fragment-shader marching cubes emit triangles only: its wireframes stay
   on the CPU). The surfaces' extraction shared by the geometry's lifecycle (`computeArenaMolecularSurface`,
   `computeArenaGaussianSurface`, the volume's by primitive); each wireframe's own `tryUseGpu`. The GPU visuals'
   signatures `dIsoArena`, never merged: no merged signature (`getMergedSignature`) and no merged visual tried
   (`merges: false` of the units builder, else it made a group's lines only to find them unmergeable); their pages
   returned on dispose (`Lines.destroy`). Estimates twice the surface's vertices (about a line a triangle: 7qpd at
   resolution 0.5, 924,900 lines and 925,124 triangles). Dawn tests: the GPU lines' count as the CPU's (a globule and
   the ring the GPU field can't compute; a globule's Gaussian wireframe; a volume's, equal), the signatures prepared
   cover the drawn arena lines (`webgpu-prepare-representation.test.ts`). Visual tests `geometry/lines/*-wireframe-gpu`
   (WebGPU against WebGL2's CPU lines; the camera fitted to a fixed sphere, `bounds`: the GPU lines' spheres the atoms'
   or the grid's, the CPU's of their vertices). Benchmarks `mc/molecular-surface-wireframe/*` (7qpd at 0.5: 1.3 s on the
   CPU, 11.9 ms; the same lines) and `frames/molecular-surface-wireframe/*` (a 10 k atom globule at 0.5: 903 → 10.5 ms
   a frame); the isosurface benchmarks' pages (molecular and Gaussian surfaces, volumes) sized by the last run's counts and reserved, as the representation's (`extractIsosurfaceSized`): their large cases were cut at the page table's initial size, 3 MiB (gyroid-256: 10.4 M triangles in 178 MiB), at about the same times.
5. **Data per vertex**: done. `Lines.Utils.prepare` reads the drawn lines' ends back for a request with `positions`
   (`readArenaVertices` by primitive: per line its start and end, the `Lines` data vertices' order) into
   `meta.vertexData`, once the lines are final (`meta.extracted`); the position iterator reads them, `NullLocation`
   beyond the drawn lines (the upper bound's rest) and before the read; a new extraction drops them. Dawn test: the
   ends read back are the CPU lines' (within the quantization, a line's ends in one cell), a `'vertex'` color theme
   by position colors them as the CPU lines'; read again after another level. Geo-export reads the drawn lines from the
   pages (as the texture mesh's): the volume isosurface's and its wireframe's export as the CPU's (Dawn).

## Not in scope

The blob surface's wireframe (no GPU field); WebGL; the line width beyond what `Lines` draws now.
