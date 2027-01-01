# Sphere raster

The pass that draws the small opaque spheres of eligible objects by compute into a visibility buffer, resolved in the
passes of opaque objects (§4), their impostors skipping what it drew (`gl/compute/sphere-raster-pass.ts`,
`sphere-raster.ts`; WebGPU with 64-bit atomics).

## 1. Eligible objects

- **What it draws**: visible, opaque, not disposed objects with a fullscreen resolve (`dSphereResolve`) whose spheres
  the impostors draw exactly (`isSphereRasterEligible`: alpha 1, no transparency layer, not x-ray, storage clipping, no
  animation, no fade by distance); merged objects only where culled on the GPU in that view. Why: the raster's output
  must be what the impostors would have drawn.

## 2. Kernels

- **Kernels by object**: an object's buffers and kernels (clip objects, region blocks, block firsts, the regions'
  dispatch; transforms and instances where not culled) are made when it is first drawn, keyed by its render item, grown
  in place.
- **Kernels by what the view needs** (`getSphereRasterKernels`): the two that write pixels are made without clip objects
  and for the nearest fronts, with either or both in pipelines of their own (`dClipObjects`, `dDepthBack`), each
  compiled when a pass is planned that draws with it. Why: they compile the longest of all, and what they do at a pixel
  is inlined at three places; read at run time, clipping and the farthest backs took three quarters of that time from
  every view, though few clip and only illumination draws backs.
- **An object whose kernels are not ready is its impostors'** in that view, the others the raster's. Why: a first clip
  object or illumination turned on neither holds a frame nor takes the other objects from the raster.
- **Released by its owner's flag**: at each prepare the pass releases the kernels of a bound object marked disposed
  (`state.disposed`), and no other object's kernels. Why: one view's list is no proof an object is gone; another view
  may draw it. So an owner that lets an object go marks it disposed, or its buffers stay for the pass's life.
- **Reported when forgotten**: in debug mode, a bound object no view listed for 60 prepares and not disposed is reported
  once with its id.
- **Held objects**: merged objects culled on the GPU keep the raster's values (not its kernels) while the last views
  draw them, those values released when no longer drawn (their impostors draw every sphere again).

## 3. Chunks

- **Room for every instance at its coarsest first** (`leastChunks`, `getInitialChunkCapacity`): the coarsest level its
  target has spheres at (its store's other objects may have more), grown to what the views want (the counts read back),
  never below what the least of now starts with (`getChunkCapacity`). An instance short of room for its level is drawn
  coarser while the others' least is kept (`hasRoomFor`). Why: the counts come frames later, and an instance without
  chunks is left out of the frame.
- **A page store's least is of its slots**: as many instances as the raster's regions may hold (laid out again in a
  frame past their rooms, `particle-store.md` §2: up to every one, as off the store), those of most chunks first
  (`getLeastChunksOfSlots`), none of the store's other objects'. Why: which instances the slots hold is the cull's, and
  one may take many chunks.
- **Past the largest buffer the least of each object comes first**, the rest shared by what each wants more
  (`shareChunks`); an unmerged object has no coarser level, so all it takes is its least. Why: scaled down alike, an
  object all at its least would lose instances to one that can draw coarser. Where the least alone are past the buffer,
  instances are left out.

## 4. The passes it is resolved in

- **The opaque pass, and illumination's input** (the `tracing` variant): one resolve by the variant of the pass
  (`PassDraws.rasterState`), its kernels the same. A resolve hands the fragment what an impostor's does, so each variant
  writes what it writes of a quad. Why: illumination draws its input anew for each frame of a moving view, and as
  impostors the spheres of a close view took a third of that frame, every sphere along a pixel shaded.
- **Illumination's back depth** (how far back everything reaches: the thickness), by the kernels of backs (§2): the far
  hit in place of the near one, clipped and capped from behind as the impostors are, the bits of its depth turned
  around, so that the same atomic maximum keeps the farthest. Never by the front's occlusion, the culler's or the
  raster's own: what the front hides counts too. Why: every sphere of the view is drawn then, as impostors three
  quarters of the inputs' time in a close view, the rest of them by the raster. What is culled on the GPU is culled from
  behind (`canvas.md`).
- **An object the frame leaves to the CPU culling is drawn by the raster in none of the frame's views**, one that is
  culled on the GPU all the same (the back depth) included. Why: `auto` leaves it out for what its dispatches cost, and
  asks for no resolve's pipeline of one below its least count.
- **What illumination draws is tested against no earlier frame's depth, where no second phase makes up for it** (objects
  not merged, with `on` and `only`: `prepareSphereRaster`'s `of`). Why: its image accumulates one drawing of the view,
  so a copy that comes into view stayed missing till the next move; the opaque pass lacks it for a frame.
- **Prepared by the pass's owner**, after the cull and outside a pass (`Renderer.prepareSphereRaster`), resolved before
  the impostors of each phase, and finished once the last phase is drawn, before the next cull or pass. Why: until then
  the objects' draws leave out what the raster drew; a glow drawn by them lacked those spheres.
- **Its pipelines are asked for with the pass's others**. Why: compiled at the first draw, a first frame would wait or
  lack the spheres.
- **What is drawn after and tested with its depth allows for the quads' rays** (the `emissive` variant of the spheres):
  nearer by what a surface's depth changes over a 256th of a pixel. Why: a quad's corners are snapped to that grid, and
  the rays through it with them, while the raster's go through the pixels' centers: steep parts of a sphere failed the
  test against their own depth, and their glow was gone. A back or a cap by its own slope, and only in an object that
  the raster draws. Why: which of two caps of a cut shows is told by less than that.
