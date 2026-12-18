# Controls

The trackball (`canvas3d/controls/trackball.ts`): the input observer's events turned into camera moves (rotate, pan,
zoom, focus) by bindings a host can change.

## 1. Input

- **Wheel**: `spinX`, `spinY` and `dz` of the observer's wheel event, its buttons and modifiers; its `x`, `y` in the
  element's CSS pixels, times the pixel ratio for the camera's window coordinates. Why: the bindings match buttons and
  modifiers alike for every input, and the camera's rays are in device pixels.
- **Pinch**: `fractionDelta` for zoom; its centre in the element's pixels (`centerX`, `centerY`, each event) for pan and
  for zoom about the pointer. Why: the camera's rays are from the element, and `startX`, `startY` is where the first
  touch landed, not the centre.
- **Drag points in one unit**: a drag's (and a pinch's pan's) points are the element's CSS pixels times the input's
  pixel ratio, read against `viewport` (drawing buffer pixels); the rotate and pan factors carry no ratio. Why: a drag
  keeps its last point between moves, and a ratio changed under a held drag (a frame resized) read the next move in CSS
  pixels against the new viewport, a turn of tens of degrees for a few pixels; page pixels also counted the element's
  offset on the page.

## 2. Zoom

- **About the target** (`zoomAbout: 'target'`, the default): a tick or a pinch scales the eye's vector from the target
  by `1 + Δ · zoomSpeed`; the target stays. Why: rotation and focus are about the target, and a zoom keeps it centred.
- **About the pointer** (`zoomAbout: 'pointer'`): the same factor scales the view about the point P where the pointer's
  ray (the pinch's centre) meets the plane through the target facing the camera: the eye's distance, and the target's
  offset from P (`target' = P + (target − P) · f`). Why: a homothety about P keeps P on its ray from the eye, so it
  stays under the pointer in perspective and orthographic views alike (an orthographic frame scales with the distance).
- **A tick**: `Δ = absMax(0.075 · spinX, 0.075 · spinY, 0.0001 · dz)`, clamped to `±maxWheelDelta`; to the zoom where
  `scrollZoom` matches, to the focus where `scrollFocus` does.
- **Distances clamped**: `minDistance`, `maxDistance` and the camera's `radiusMax · 1000`. About the pointer the factor
  is clamped before the target moves. Why: clamping the eye after the move would shift P off the pointer.
- **A drag zooms about the target**: `dragZoom` and `dragFocusZoom` keep the target whatever `zoomAbout` says. Why: a
  drag has no fixed point under the pointer.
