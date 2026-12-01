## Struct\*: v5's params reachable

- The device's settings take the rest of v5's Viewport: postprocessing and its antialiasing, the checkered transparent
  background, depth peeling's passes, the volumes' resolution, pick padding and alpha threshold, the engine's camera
  reset (duration, easing, trajectory), manual reset, the trackball's other params, stereo's eyes, the interaction
  helper, the renderer's device items, the viewport, the XR pointer and scene; Settings and the canvas card show them.
- `trajectory.set-options` gains v5's direction and timings (`fixed`, `computed` at `targetFps`, `sequential` at most
  `maxFps`); the frames inspector and the Animation panel show them.
- The rest of v5's selection queries are target keywords (`trace`, `helix`, `sheet`, `ring`, `aromatic-ring`,
  `disulfide-bridge`, `ligand-with-connected`, `surroundings`, `covalently-bonded`, …); those of the selection read the
  live selection.
- Blob surface and polyhedron representations.
- `volume.set-streaming`: v5's static box by its corners, the camera view's radius and dynamic detail, auto's selection
  detail. `snapshot.set-camera-transition` takes an easing. `camera.reset-axes` (v5's Reset Axes, in Reset camera's
  menu). `component.add { checkExisting }`, v5's default false: a component is added each time unless asked to reuse
  one. JPEG and WebP export at v5's quality, 0.9.
