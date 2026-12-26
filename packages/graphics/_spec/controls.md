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

- **Keys** (`attribs.bindings`): a key moves the camera while held, the pointer over the frame; let go it stops whatever
  modifiers are held by then (a binding with modifiers would else never see its release). Page Up and Page Down, bound,
  do not scroll the page as well.
- **A press that is a click moves nothing**: the observer holds its drag back (core `util` › Presses), so a click that
  slips a pixel or two neither turns the camera nor counts as a turn. The hover stays on what was pressed while a button
  is held (`InteractionHelper`; an XR ray excepted).
- **A camera set on purpose is counted** (`Camera.placements`): a view given to `setState` (position, target or up),
  whoever gives it, and a person's drag, wheel, pinch, pointer-lock move or bound key (`camera.placed()`). What only
  runs on is not: the trackball's spin and rock, and a move that says so (`runsOn`: an animation's spin, a video's).
  Why: who puts the camera back must leave a view somebody chose, and the camera alone does not say how it got there.
- **A person's input stops an eased move where it is** (`CameraTransitionManager.stop`, by `placed`) and goes on from
  there; the field of view, the fog and the scene's reach (`radiusMax`) are the move's. A press held still stops
  nothing. Why: the move wrote over the turn at each frame, and the turn still counted as the person's.

## 2. Zoom

- **About the target** (`zoomAbout: 'target'`, the default): a tick scales the eye's vector from the target by
  `1 + Δ · zoomSpeed`, a pinch by its own factor; the target stays. Why: rotation and focus are about the target, and a
  zoom keeps it centred.
- **About the pointer** (`zoomAbout: 'pointer'`): the same factor scales the view about the point P where the pointer's
  ray (the pinch's centre) meets the plane through the target facing the camera: the eye's distance, and the target's
  offset from P (`target' = P + (target − P) · f`). Why: a homothety about P keeps P on its ray from the eye, so it
  stays under the pointer in perspective and orthographic views alike (an orthographic frame scales with the distance).
- **A tick**: `Δ = absMax(0.075 · spinX, 0.075 · spinY, 0.0001 · dz)`, clamped to `±maxWheelDelta`; to the zoom where
  `scrollZoom` matches, to the focus where `scrollFocus` does.
- **A pinch follows the fingers**: the distance times the fingers' distance where they began over where it is now,
  whatever `zoomSpeed` says (`gestureScaleFactor`, 1, is its exponent). Damped, each frame takes its part of what is
  left as a logarithm, so the parts multiply to that ratio at any frame rate and only the glide is damped. Why: a tick's
  way (`zoomSpeed` times the change and, damped, the whole remainder again on every frame) took a camera from 75 to 12 Å
  for fingers 60 to 76 px apart. A tick keeps that way: its feel is tuned to it. Test: `trackball-pinch.test.ts`.
- **Distances clamped**: `minDistance`, `maxDistance` and the camera's `radiusMax · 1000`. About the pointer the factor
  is clamped before the target moves. Why: clamping the eye after the move would shift P off the pointer.
- **A drag zooms about the target**: `dragZoom` and `dragFocusZoom` keep the target whatever `zoomAbout` says. Why: a
  drag has no fixed point under the pointer.
