# Sphere raster

The pass that draws the small opaque spheres of eligible objects by compute into a visibility buffer, resolved in the
opaque pass, their impostors skipping what it drew (`gl/compute/sphere-raster-pass.ts`, `sphere-raster.ts`; WebGPU with
64-bit atomics).

## 1. Eligible objects

- **What it draws**: visible, opaque, not disposed objects with a fullscreen resolve (`dSphereResolve`) whose spheres
  the impostors draw exactly (`isSphereRasterEligible`: alpha 1, no transparency layer, not x-ray, storage clipping, no
  animation, no fade by distance); merged objects only where culled on the GPU in that view. Why: the raster's output
  must be what the impostors would have drawn.

## 2. Kernels

- **Kernels by object**: an object's buffers and kernels (clip objects, region blocks, block firsts, the regions'
  dispatch; transforms and instances where not culled) are made when it is first drawn, keyed by its render item, grown
  in place.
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
