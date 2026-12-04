## Struct\*: the camera and Snapshots

- Camera: every move eases over its duration from its first frame; a transition no longer cuts after the view was idle,
  so Reset, Orient and Snapshots' Play always animate. A move is remembered for Back; Reset where the camera already is
  says so and records nothing. (`@molstar/graphics`' `CameraTransitionManager` starts a transition at the first tick
  after `apply`: a one-frame delay under a continuous loop.)
- Snapshots: clicking a row selects it and the editor shows it; its buttons (Retake, ⋯) keep their own clicks. Steps
  without a picture show a numbered tile. Share is removed.
- Story: the step counter ("3 / 48") opens a list to go straight to any step, filterable by title or number
  (`PlaybackLabels.goToStep`).
- Export: "Upload to the state server" is removed (the viewer has no state server; the plugin keeps `session.upload`).
- Command menu: Preset runs on pick, with no live preview (`config.presets.preview`, off by default).
- PyMOL console: `set transparency, 1` and the other `*_transparency` settings make atoms fully transparent, as in
  PyMOL; transparency is not a hide (Show keeps it; hide layers are marked `role: 'hide'`).
- Scene: Enter on a row selects it as a click does (Shift+Enter adds) and no longer focuses the camera.
- `@molstar/ui`'s `reorderRows`: no drag starts from a button, link or field in a handle; a whole-row handle's click is
  the row's, with its modifiers.
