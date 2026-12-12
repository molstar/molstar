# Draft: an object a page store drops is disposed

For [page-store](../../../design/page-store.md) and [sphere-raster](../../../design/sphere-raster.md); folded into them
when agreed.

## D1: the store disposes what it drops

Every merged render object the paged target object lets go is marked disposed (`state.disposed = true`) at the moment
it is dropped: in `reset()` (`paged.ts:428–443`) and in `createPool` (`:495–540`, the object made again with a grown
pool), as `Visual.destroy` does for a visual's object (`particles/visual.ts:462–468`). Why: the passes that hold
buffers for an object (the sphere raster's kernels, `sphere-raster-pass.ts:185–189`) release them by that flag; an
object dropped unmarked keeps them for the pass's life.

The object has a state of its own, a copy of its first member's made with it: the member's state object is not the
object's, so disposing the one leaves the other (and every object made later from the member) as it was. The
representation sets the object's visibility and pickability after every update, so nothing it set is lost.

A rule for the spec (particle-store › Resets): "an object the store drops is disposed when dropped; nothing draws it
after".

## D2: no second guard in the pass

The sphere raster keeps releasing by `state.disposed` alone. A renderable not listed in one `prepare` may be drawn by
another view of the same canvas (the pass is shared by the views, `held` spans them), so "not listed" is no proof it is
gone. In debug mode, a bound object unlisted by every view for 60 prepares and not disposed is logged with its id, so a
next owner that forgets is found.

## Tests

- Quick: an update that resets leaves the previous `renderObject` disposed; one that does not (a page added) leaves it
  not disposed.
- Dawn: storage buffers created minus destroyed, over three cycles of two lists drawn in turn, equal after cycle 1 and
  cycle 3.
