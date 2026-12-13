## Graphics

- Trackball: `zoomAbout: 'pointer'` zooms the wheel and the pinch about the point under the pointer (`'target'`, the
  default, as before).
- Canvas interaction: `picking: 'off'` skips the hover and click picks, the events still sent; the hover and click
  events carry the `pickingId` their loci was made from.
- `Canvas3D.update` made in a frame's `frameStarted` (with `keepBoundingSphere`) is drawn by that frame and no longer
  forces another.
