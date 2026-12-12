# Trackball: wheel and pinch zoom about the target

## Intent

The trackball (`canvas3d/controls/trackball.ts`) turns the input observer's events (`@molstar/core`,
`util/input/input-observer.ts`) into camera moves: rotate, pan, zoom, focus, by bindings a host can change.

## Precedents

- Orbit controls (three.js `OrbitControls`, Blender's view navigation): taken, zoom as the eye's distance to a target
  scaled by a factor; not taken, zoom to the cursor (an option there).

## Decision

### Input read

- **Wheel**: `WheelInput`'s `spinX`, `spinY` and `dz` (from `normalizeWheel`: a spin of ±1 a notch, a pixel delta
  without a legacy `wheelDelta` taken as one notch), its buttons and modifiers (the observer's tracked keys).
- **Pinch**: `PinchInput`'s `fractionDelta` for zoom; its centre in page pixels (`centerPageX/Y`) for pan; a pinch's
  zoom about the pointer is about where it started (`startX/Y`, element pixels).

### Zoom

- **About the target**: `zoomCamera` scales the eye's vector from the target by `1 + Δ · zoomSpeed`; the target stays.
- **A wheel tick**: `Δ = absMax(0.075 · spinX, 0.075 · spinY, 0.0001 · dz)`, clamped to `±maxWheelDelta`, to the
  zoom where `scrollZoom` matches and to the focus where `scrollFocus` does.
- **Distances clamped**: `minDistance`, `maxDistance` and the camera's `radiusMax`.
- **About the pointer, by choice**: `zoomAbout: 'target' | 'pointer'` (`'target'` by default, every caller unchanged).
  `'pointer'`: the wheel's and the pinch's zoom move the target with the eye so the point under the pointer stays
  under it, perspective and orthographic, the step clamped as about the target. Why: a reader zooms into what they
  look at, without each host reimplementing the wheel.

## Rejected alternatives

- A dolly through the scene with no target: the camera's target is what rotation and focus are about.
- Zoom about the pointer by default: every host's wheel would change under it.

## Consequences

- A caller that wants zoom about the pointer sets `zoomAbout`; the target moves with each step, so rotation is about
  the last zoom's point.
- A trackpad's pixel deltas zoom a whole notch each event.

## Tensions

- Zoom about the target keeps rotation centred; zoom about the pointer follows what the reader looks at.

## Self-check

The claim: zoom about the target serves every host. Negated: hosts zoom about the pointer. Both hold: the option
serves the second without changing the first.

## In the specs

| Decision | Where |
|---|---|
| Input read | controls › 1. Input |
| Zoom; about the pointer | controls › 2. Zoom |
