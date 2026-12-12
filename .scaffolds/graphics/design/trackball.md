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
- **Pinch**: `PinchInput`'s `fractionDelta` for zoom; its centre in page pixels (`centerPageX/Y`) for pan.

### Zoom

- **About the target**: `zoomCamera` scales the eye's vector from the target by `1 + Δ · zoomSpeed`; the target stays.
- **A wheel tick**: `Δ = absMax(0.075 · spinX, 0.075 · spinY, 0.0001 · dz)`, clamped to `±maxWheelDelta`, to the
  zoom where `scrollZoom` matches and to the focus where `scrollFocus` does.
- **Distances clamped**: `minDistance`, `maxDistance` and the camera's `radiusMax`.

## Rejected alternatives

- A dolly through the scene with no target: the camera's target is what rotation and focus are about.

## Consequences

- A caller that wants zoom about the pointer empties `scrollZoom` and repeats the factor and the clamp.
- A trackpad's pixel deltas zoom a whole notch each event.

## Tensions

- Zoom about the target keeps rotation centred; zoom about the pointer follows what the reader looks at.

## Self-check

The claim: zoom about the target serves every host. Negated: hosts zoom about the pointer. That world explains callers
reimplementing the wheel; an option answers it without changing the default.

## In the specs

| Decision | Where |
|---|---|
| Input read | controls › Input |
| Zoom | controls › Zoom |
