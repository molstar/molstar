## Struct\*: the shell

- Every side panel docks in the side slot (Story, the PAE plot, any panel opened over another); Settings no longer
  closes the PAE pane.
- One Settings tab: the canvas groups (part of the scene) first, then the preferences.
- The theme is kept between visits and set before the first paint, so a dark theme never flashes white; an embedded
  viewer keeps nothing.
- The state tree and an Animation panel on the rail.
- Snapshots split as Scene: a snapshot is picked by a click, ⋯ More works, each step has its camera transition
  (`snapshot.set-camera-transition`), Preview is gone.
- The view menu has View (Spin, Measure, Illumination, XR), Panels and Layout (Fullscreen, Show/Hide controls, the
  panels' state and display); Expand is one click; Sequence opens Scene at its row.
- Scene's Extras (open by default) with a Unit cell row, one cell per model; the surfaces among the quick types.
- A lazily checked row that turns out unavailable stays, muted, with its reason; Assembly symmetry is offered only where
  it can apply.
- A panel no longer stays narrow after a narrow moment.
