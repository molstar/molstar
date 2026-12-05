## Struct\*: the plugin's and the viewer's correctness

- Scene inspector: a second pointer down while a press is open ends the open press first; its edits are committed, and
  the inspector no longer stays in editing.
- `plugin.events.canvas` emits `resized`, `context-lost` and `context-restored` (from the engine's canvas and context).
- Snapshots: a removed step's picture is deleted once it can no longer be restored (a newer removal, its restore time
  passed, a clear); playback waits while the next step is still being shown (never two steps applied at once).
- `commands.group()` after `dispose()` is refused with `struct.plugin.disposed`.
- A removed structure's density streaming and style-layer states are let go.
- `camera.frame` frames as v5 (a target at r + 4 Å, the scene as its reset), with a view and headless;
  `config.camera.framePadding` (now 0) adds a fraction of the radius on top.
- The sequence band keeps the structure shown last when an earlier show finishes late.
- Stores: a preference written after dispose is dropped.
- Config: `presets.defaultHierarchy` is read by a load that names no hierarchy; the scene's palette is saved with a
  session, and a session with its scene and no palette (v5's) opens with `themes.palette.legacy` (`standard`).
- Config keys nothing read are removed: `reporting.toast` (`minSeverity`, `holdMs`), `interaction.touch` (`holdMs`,
  `hover`), `interaction.plot.click`, `interaction.labels.maxLines`, `interaction.channels.<name>.color`,
  `interaction.granularity.lasso`, `canvas.contextRestoreTimeoutMs`, `canvas.frameBudgetMs`,
  `particles.star.tomograms`, `component.reresolveOnFrame`.
