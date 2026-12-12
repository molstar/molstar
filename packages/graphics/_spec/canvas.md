# Canvas

The canvas (`canvas3d/canvas3d.ts`): its frame loop, what draws a frame and what a frame draws.

## 1. Frames

- **A changed representation forces a frame**: `update` (and adding or removing one) sets a draw forced once the scene
  is committed, at the next tick. Why: what changed is drawn though no camera moved.
- **Written in `frameStarted`, drawn by that frame**: an `update` with `keepBoundingSphere` made while a scene frame's
  `frameStarted` is emitted forces no frame after; the frame's passes, which run after the event, draw its values. Why:
  a value written each frame (an animation's) would otherwise force a frame after its last write. Not for a marking or
  output frame (they draw no scene), nor where the bounds change (the camera's planes were fitted before the event: the
  forced frame fits them again).
