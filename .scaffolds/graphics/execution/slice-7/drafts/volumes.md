# Volumes: a slice from the grid's texture, its thickness, a surface made in a worker

## Intent

A slice follows its plane as the pointer moves it, averages over a thickness about it, and answers a pick with the cell
it shows. An isosurface is a function of an array, run on any thread.

## As it stands

Measured on an Apple laptop, float32 grids of 1.5 Å cells, Dawn at 512²; medians of 7.

- **A slice is an image built on the CPU for each plane** (`repr/volume/slice.ts:118`, `createImage`): colour, group and
  value texels, and a `Map` from cell to texels (`:230`). Any plane, level or colour change asks for it (`:781`), with
  the colours and the marks (`visual.ts:254`, `:293`).
  - A moved plane, uniform colour, in ms: grid mode 3, 9, 23 for 128³, 256³, 384³; frame 23, 100, 236; plane 13, 56,
    174. By value: up to 68 (grid), 135 (frame) at 256³. An image taken after it, or after no change: about 5 ms.
  - 18 bytes of arrays a texel, besides the map: 8 MB a move in frame mode at 256³ (by count).
- **Three placements of it are off** (read from its corners, 16³ grids):
  - plane mode's quad has a side in cells, used as Å (`:425`): at 10 Å a cell, 28 Å across a box of 160 Å;
  - frame mode's texels are an Å each whatever the cell (`:204`, `:376`): at 512³ and 10 Å, 8868² texels;
  - grid mode draws a cell half a cell from its place in the plane (`:480`), and from the isosurface; frame and plane
    modes answer a pick with the cell below the point (`Math.trunc`, `:291`), not the nearest.
- **Direct volumes have a 3D texture of the grid** (`direct-volume.ts:126`, `createVolumeTexture3d`): one channel,
  normalized by min and max, linear, x fastest; up to half `max3dTextureSize` a side; WebGL2 and WebGPU. Each visual
  makes its own and destroys it. The shader takes a cell as the nearest grid point, its index by `dAxisOrder`.
- **The GPU isosurface has no such texture**: a 2D atlas on WebGL (`isosurface.ts:252`), a storage buffer on WebGPU
  (`:305`), each cached on the volume until it is disposed. A slice can share the direct volume's, not the surface's.
- **Making the texture** at 256³: 116 ms as bytes, 168 as floats, 1070 as half floats. The conversion is most of that:
  `toHalfFloat` a value at a time 222 ms alone, its same tables in one loop over an array 15 to 29, bit for bit.
- **Marching cubes are pure already** (`@molstar/core/math/geometry/marching-cubes/algorithm.ts:85`): a `Tensor`, a
  level, a `RuntimeContext` interface and a builder. Only the builder that keeps its arrays makes a `Mesh`
  (`geo/util/marching-cubes/builder.ts:19`). `createVolumeIsosurfaceMesh` adds the `Volume` and the transform.
- **No worker in the repository**; `.v6/plans/workers.md` leaves one that imports library code to its first use. An app
  is one entry, and a `single` file for some (`scripts/esbuild/app.mjs:298`).

## Decision: a slice from the texture

| Rule | Why |
|---|---|
| The image geometry has a source (`dImageSource`): its texels, or a volume's 3D texture and a plane. One render object kind, one slice visual | trim, clip, marking, alpha, picking and the opaque rule are the image's; a kind of its own would repeat them in two shader languages |
| A fragment's position in the grid is `uCartnToGrid` times its place on the quad: the value is read there, the cell is the nearest grid point | no matrix but the grid's is needed, so skewed cells are drawn right; the cell is the direct volume's |
| The quad is square, centred on the plane's point nearest the box's centre, as wide as the box's sphere; fragments outside `[-0.5, n - 0.5)` are dropped | it covers the box in all three modes, and each outer cell is drawn whole |
| The three modes give a point, a normal and in-plane axes (one function over `getFrame`, `getSliceInfo` and the plane's params); the params keep their meaning | saved states read as before |
| A moved plane, level or thickness writes uniforms and the quad's corners: a builder hook beside `setUpdateState` changes the geometry's cells, with no colours, locations or marks made again | `createGeometry` would reset a mark a cell (16.8 M at 256³) and the marks with them |
| The level cuts by the value read; the fragment takes the object's alpha, and the geometry says `opaque` | `_spec/geometry.md` §2 |
| Colour: uniform, times the value; by value, the palette over its normalized domain (`'direct'`, the provider listing `direct-location`). Any other theme takes the CPU image | a theme's `color(location)` is a function, not a texture |
| `interpolation`: `nearest` the cell; the cubic ones 4 × 4 reads along the in-plane axes, a cell apart, of the value before its colour | grid mode then filters the plane's own cells only, as the image does |
| Picks and marks are by cell and instance: `createVolumeCellLocationIterator`, `eachVolumeLoci`; the cell's index is its grid point by the tensor's strides (`Tensor.strides`), in integers | no map is needed, a mark stays with its cell as the plane moves, and floats end at 2^24 cells |
| A periodic volume draws an instance a unit cell, each keeping its part of the one plane; a vertex shader collapses the quad of a cell the plane misses; reads across a face are fetched and mixed by hand | the instance picked is the volume's own, and the texture is one unit cell |
| The texture is the volume's, counted: the first visual of a graphics context and data type makes it, the last lets it go; direct volumes take it too | slices and a direct volume of one grid hold one texture; kept until the volume goes, it would outlive its use |
| Half floats, through an array conversion in core beside `toHalfFloat`; filled in layers, yielding between them | 256 levels band a narrow domain; 32-bit floats are twice the memory and not filtered on every device |

**The CPU image stays** where there is no 3D texture (WebGL1, no graphics context), a side over half `max3dTextureSize`,
more than 512 MB of texture, a space without strides, another theme, or `tryUseGpu` off (the isosurface's param and
name). The reason goes to `logGpuFallback`. It has the same placement, nearest cell and thickness, a texel a smallest
cell edge. A change of source makes the render object anew: a periodic image is one quad, not an instance a cell.

**Cost then, measured** (Apple M4, Node, 256³, a context whose textures keep nothing): a moved plane 0.04 ms in grid mode
and 0.06 ms in frame mode, against 6 ms and 48 ms for the image made again; the first slice 37 to 42 ms (the half-float
layers; the upload not counted), against 11.5 ms (grid) and 60 ms (frame) for the image. The slab over 1600 × 1000 on
Dawn (Metal, the same machine), an image drawn and read back, median of 7: 2.1, 2.7 and 2.9 ms at 1, 9 and 63 samples,
the empty scene 3.0 ms, so 63 samples are well under 8 ms here. With a highlight (the marking pass too) 2.1, 3.0 and
2.9 ms. The pick pass (400 × 250, drawn and read back, median of 11): 0.57 ms at 1 sample, 0.46 ms at 63 with no level,
0.54 ms at 63 with a level of 0.2 (all 63 read), the empty scene 0.52 ms: below what wall clocks tell apart; no
timestamp queries.  Memory at 256³: 34 MB of texture, filled a megacell of layers at a time;
per move, none.

**Exports.** Images and the tracer draw the same object. Geometry export has no case for images and skips it, as now.

### What the pieces need

| Rule | Why |
|---|---|
| The visual's builder says its source, `source(volume, props, theme, graphics)`, compared in `prepareUpdate`; another makes the render object anew and lets the old source go | the source depends on the theme, which `mustRecreate` is not given; `dispose` alone runs only at the end |
| `Texture` writes at a z offset, on both backends, and the array filled from is not kept. The shared entry is keyed by context, grid and type (`gl/shared-texture.ts` extended, if it can wait for a fill) and holds one promise later visuals await; an aborted or failed fill drops it; a visual destroyed meanwhile lets go on arrival | filled in layers it needs the offset; a kept array is the texture's memory again |
| A context change moves no shared texture: `transferTextures` passes it by, and its visuals acquire it again | it copies an object at a time: each sharer would hold its own, uncounted |
| A periodic instance's point of the plane, in its own cell's frame, is data by `aInstance`, written by the hook; the normal is shared | `aTransform` has the cell's and the representation's transforms in one |
| The position in the grid is computed at the quad's corners in doubles and interpolated; the fragment multiplies by no matrix | at 1e5 Å a float is 0.008 Å apart, and a product loses more |
| The quad is of `[-0.5, n - 0.5]`; the bounds are the box's sphere, set again by the hook after the corners | the grid's own sphere cuts the outer cells' halves; the quad's own sphere (it is as wide as the box's diagonal) would be larger than what is drawn, the box's holds every fragment drawn and stays as the plane moves |
| The CPU image colours a `direct` theme itself, its value over the normalized domain as the palette's index | such a theme has no colour by location: a refused slice would be one flat colour |
| The slice keeps its count of marks; layers (overpaint and its kin) take 4 bytes a cell and go by instance past a stated bound | clearing one mark would read a marker a cell; 67 MB a layer at 256³ |
| A builder's flag keeps the picked group under instance granularity | question 4: the pick answers its cell, the marking the whole slice |
| Prepared pipelines list both sources; the slab's count and aggregation are uniforms | the signatures see neither volume nor theme; scrubbing a radius compiles nothing |
| A pass that draws no colour skips the slab's reads where the level cuts nothing | picking, depth and marking would each pay the whole slab |
| The cubic's reads are a smallest cell edge apart along the in-plane axes in frame and plane modes, a cell in grid mode | a skewed or uneven cell has no one spacing |

The CPU image's periodic mapping divides translations by component (`model/volume/volume.ts:517`), wrong in skewed cells:
mended with it.

## Decision: a thickness

`slab`, a `MappedStatic` on the slice, `off` by default: `slices` or `angstrom`, each `{ radius, aggregation }`,
`aggregation` being a `SlabAggregation` (exported, the param and its type): `mean` (default), `max` or `min`. The radius is what is taken on each side of the slice: `slices`
with 2 reads 5 layers, `angstrom` with 10 a slab 20 Å thick.

| Rule | Why |
|---|---|
| Two units, slices and a length | a count is how a tomogram is read, layer by layer; a length means the same in every volume |
| The whole slab centred on the plane, along the plane's true normal but for grid mode's `slices` | a length means the same in every mode and skewed cell |
| A radius, not a whole thickness | the slab is centred on the slice chosen whatever the number; a count of layers would have to be odd |
| `slices`: a whole number, 1 to 31 | at most 63 layers, each read; none is `off`, said one way |
| In grid mode `slices` steps along the grid's axis, the same cell of each layer, a stored value each | the aggregate of the data itself, nothing interpolated between layers |
| In frame and plane mode a slice is a smallest cell edge thick, its values interpolated | a tilted plane has no layers |
| `angstrom`: a sample each half of the smallest cell edge, odd in number, 63 at most. For `mean` a wider slab spreads them, its greatest radius half the volume's size; for `max` and `min` the radius ends where they are half an edge apart (15.5 edges) | twice a cell misses none; a spread mean is still near the mean, a spread maximum loses its peaks and flickers as the plane moves; the bound is the shader's loop |
| The values are aggregated, then coloured and cut by the level; `max` and `min` skip no sample the mean counts | the aggregate of the data, not of colours |
| With a thickness, reads are linear, or `nearest` if asked | cubic would be 16 reads a sample; a mean already smooths |
| A sample outside the box is not counted; a periodic one wraps | a face would darken towards 0 |
| A plane outside the box draws nothing, though its slab reaches in | what is drawn is on the plane, so it is picked and clipped there |
| A pick answers the cell on the plane | one cell, the one under the pointer |

## Decision: a surface in a worker

- **The function** (core, beside `algorithm.ts`): `computeIsosurface(input, options?)`.
  - Takes `data` (a typed array), `dimensions`, `axisOrder`, `isoLevel`, and optionally `transform` (16 numbers),
    `wrap`, `box` and `groups` (each vertex's cell).
  - Gives a promise of `{ vertices, normals, indices, groups?, vertexCount, triangleCount, bounds }`, each array alone
    in its buffer and of its exact length. `getIsosurfaceBuffers(result)` lists them for a transfer.
  - Reuses `computeMarchingCubes` whole. The mesh builder's array part moves to core, the graphics builder wraps it;
    `Mesh.create` takes the result. Core alone, because it bundles to 81 kB minified and through the mesh builder 456.
- **Cancellation and progress**: `options` has a `signal` and `onProgress(done, total)`. They are a `RuntimeContext`
  that yields by time between layers. Why: a thread in a loop reads no message, a yield lets the abort in; `terminate()` is
  the owner's last resort and loses the grid. Without options it runs through.
- **The worker's side**: `serveIsosurface(scope)`, over anything with `postMessage` and `onmessage` (a worker's `self`,
  a `MessagePort`, Node's `parentPort`). It keeps a grid by id, so a level is a small message; requests are by id.
- **The caller's side**: a client over a given `Worker` or port. It transfers the grid only if told to (its array is
  then empty), keeps the latest waiting request of a surface, and without a worker, or after its `error`, runs the
  function where it is, with the same results.
- **Measured** in a Node worker: 256³ to 1.9 M triangles in 147 to 176 ms, posting under 0.1 ms; the caller's thread is
  free meanwhile. The isosurface representation does not use it: it has the GPU, and its CPU path yields.
- **An app's build**: `molstar.workers` in the manifest, output name to entry. Each is built as one self-contained
  classic script beside the app (as `single`: no splitting), in `--dev` too, with a budget of its own. The app gives
  the client its URL, as `images/` are found from the page. Classic, so that script and module apps both start it; a
  single-file app has none unless its page gives a URL.
- **Packages** never start a worker: they export the function, `serveIsosurface` and the client. A bundler's user writes
  a two-line module calling `serveIsosurface(self)` and `new Worker(new URL('./that.js', import.meta.url))`; Node's
  calls it on `parentPort`. Why: `new URL` in a library is read by some bundlers and not others, and a script build has no
  `import.meta`.

## Public API and saved states

Additive: `slab` and `tryUseGpu` on the slice (a saved state without them gets the defaults), the image's source,
the visual builder's hook, core's functions, the manifest's key. Changed: a slice's groups are cells, not texels, for
code that reads raw picking ids; loci are the same. Pictures change: grid slices by half a cell, plane slices to the
whole box, cubic filtering of values before their colour. No param changes its name or meaning.

## What lands apart, the smallest first

1. The CPU image's three placements and its texel size.
2. The array conversion to half floats, for direct volumes and the isosurface's atlas too.
3. `computeIsosurface`, then its serve and client, then the manifest's workers: no file shared with the slices.
4. The volume's counted texture, taken by direct volumes.
5. The image's source, the hook, the slice from the texture: both shaders together.
6. The thickness, in the shaders and the CPU image.

## Tests

- **Quick**: corners and texel of a known cell in the three modes, at 1 and 10 Å, skewed; the conversion against
  `toHalfFloat`; the texture's count (shared, let go, another context); a moved plane makes no geometry and keeps its
  marks (by count); the samples of a thickness; `computeIsosurface` against the mesh path, aborted, its buffers; serve
  and client over a `MessageChannel`, and with no worker.
- **Medium, Dawn**: one skewed grid with a peak cell, a mode each: its pixel, its pick and its mark against the CPU
  image's; a thickness over a ramp and at a face; a periodic pick in a second unit cell. The shader compiled for each
  source and variant. WebGL2: the same file where `gl` gives a 3D texture, else by hand.
- **Heavy**: a moved plane's CPU time at 256³ (`itWithin`, 2 ms); a built worker started.

## Risks

- The average's fragment cost is not measured: 63 linear reads a pixel over a large canvas on an integrated GPU.
- Two shader languages are kept equal by the tests alone; WebGL2 has no case in CI if `gl` gives WebGL1.
- Above 50 M cells `instanceGranularity: 'auto'` marks the whole slice and its pick loses the cell (`visual.ts:441`).
- A grid's first slice waits for its texture; a scene of one still slice pays it for nothing.

## Open questions

1. **Grid slices move by half a cell to their true place: accept the changed pictures?** Recommended: yes, in step 1.
2. **The texture by default, or only after a first move?** Recommended: by default, `tryUseGpu` to refuse it. Waiting
   for a move saves a still slice 0.1 s and keeps two paths live in one object.
3. **Half floats or bytes?** Recommended: half floats. A direct volume of bytes beside it then holds its own texture.
4. **Above 50 M cells: lose the cell of a pick?** Recommended: no; the slice answers its cell and only the marking is
   the whole slice's. `instanceGranularity` off marks cells, a byte each.
5. **512 MB the bound of the texture?** Recommended: yes (1024 × 1024 × 256), a constant, the image past it.
6. **Cubic filtering off under a thickness?** Recommended: yes, though the look steps from 0 to the first thickness.
7. **The app's worker a file beside it, or inlined as a `Blob` URL?** Recommended: the file; inlining needs
   `worker-src blob:` of the page and puts 81 kB in every bundle. It settles the plan's options 2 and 3 for library
   code.
8. **A built worker in the distribution, for pages without a bundler?** Recommended: later, when one asks.
