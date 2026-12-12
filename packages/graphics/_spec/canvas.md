# Canvas

The canvas (`canvas3d/canvas3d.ts`): its frame loop, what draws a frame and what a frame draws.

## 1. Frames

- **A changed representation forces a frame**: `update` (and adding or removing one) sets a draw forced once the scene
  is committed, at the next tick. Why: what changed is drawn though no camera moved.
- **Written in `frameStarted`, drawn by that frame**: an `update` with `keepBoundingSphere` made while a fresh scene
  frame's `frameStarted` is emitted forces no frame after; the frame's passes, which run after the event, draw its
  values. Fresh: drawn anew (`shouldRender`), so its accumulation (temporal samples, illumination) was restarted before
  the event and its picks are marked stale after it. Why: a value written each frame (an animation's) would otherwise
  force a frame after its last write. Forced as before in a further sample or iteration over the last frame (its
  accumulation would blend the old values with the new, its picks read stale ids), in a marking or output frame (they
  draw no scene), and where the bounds change (the camera's planes were fitted before the event: the forced frame fits
  them again). An update needing new programs holds the frames until they are ready, and the hold's release asks for a
  frame.
