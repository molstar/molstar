# Mocks, batch 1: what the mocks found (2026-11-24)

Six mocks (`packages/struct/storybook/src/_stories/mocks/{Shell,Scene,Selection,Commands,Export,StagePane}`, brief
`briefs/mocks-batch-1.md`), each story with its own `gap:` and `question:` notes under it in Storybook
(`Struct*/Viewer/Design/Mocks/…`). This page groups them by what they change, for the author's play-through and the
drafts' next revision. The orchestrator's own look in the browser adds the lines marked (look).

## The models the drafts are missing (the surface a custom UI needs)

- **Selection**: `models.selection` gives a summary, not the selection: no target or bundle per structure (`asTarget()`
  is drafted but not in the shape), no "last picked" (the range start for Shift+click), no named list
  (`models.selection.named`), no mode or granularity. Every mock that shows the selection kept it beside the model.
- **Scene**: no per-group loading state (a lazy group's "pending"); a scene node cannot say a fetch finished;
  `SceneNode.label` is both "collision-suffixed" and "the suffix is display only" (scene-model.md: pick one; the mocks
  derive it in the view).
- **Export**: no model for the image settings, the preview state (settled, stale) or the export queue (running,
  waiting, tile progress); a host's UI or a headless test needs them read-only.
- **Long commands**: `commands.run` results have no progress or running shape (an export's tiles, a fetch's busy and
  failed states); reporting.md's tasks need a link from a run to its task.
- **Stage pane**: where its dock side and size are kept (a plugin model saved with the session, or viewer state); what
  a pane view's context holds (dock, body size).

## Commands the drafts lack or name twice

- No ids for: opening, showing, closing, docking, resizing a stage pane; `measurement.start`; `clipping.add`;
  `selection.restore` (an older history entry; `selection.previous` restores only the newest); `export.cancel` (or is
  Cancel the view's abort of its own call?); `export.plan` or a dry-run flag (the card checks a request with the
  command's rules).
- `representation.hide` (views.md) vs `representation.set-visibility` (ux-principles.md's matrix): one name.
- Do `representation.color`, `.set`, `.hide` take `{ target }` (the selection) as well as a node?
- `highlight.set`, `highlight.mark`, `highlight.clear` have no argument shapes; is a plot's crosshair `preview` or a
  mark owned by the plot?
- `representation.update` must carry the changed path (nested groups are otherwise replaced whole) and a coalesce key
  (a slider's moves are one undo step at release).
- Which commands are on a rail press: is opening a panel a command (`view.open`) for every caller, or view state?

## `@molstar/ui` additions the mocks needed

- **Shell**: a minimum canvas width (`viewerSpec.stagePane.minCanvasPx`; today the shell keeps 240 and a share rule:
  at 800 px a panel and a pane leave the canvas 190 px wide (look)); a card width option (the export card wants 640 px,
  the right column is 340); a pane that becomes a card or sheet in compact; `layout.sheet.height`; a compact height
  rule and a side sheet for landscape phones; a Back row on cards (or Back is Close).
- **Command menu**: a slot for a second control in a format (the query language); a longer explanation than one line
  (the parsed query, an error position); `not-found` and `invalid` told apart; a failed run's hint on its own line and
  its `field` putting the caret in that field; a per-tile `when` in a form (a theme that does not apply to this
  structure); tile grids with auto-fill columns.
- **Params form**: a row for a param no editor claims ("Edit in …"); paging past two levels inside the fold, and a
  fold head that says what changed; count of "N at default" (leaves or top-level entries).
- **Context menu**: a title row; thumbnails and descriptions per item (the Preset group).
- **Rows**: facts on the label's line or a second line (at 340 px most facts are cut); a chevron and a kind icon both
  (one icon slot today).
- **Painted theme tiles**: needed by the inspector and by Color by: promote when both land.
- **Export card** (look): at an 800 px viewport the 640 px card pushes Custom and Download out of view; a narrow rule
  for the card itself.

## Behavior questions for the author

- Panels: with nothing loaded, do Scene, Selection and Snapshots stay on the rail (the mocks: yes, stable)?
- Does the 340 px panel fold by itself while a stage pane is open on a small screen?
- Is embedded mode only a host's option, or also chosen by size?
- Double-click: two `selection.set` before `focus.set` (harmless?), or does the first click wait?
- Saving a named selection under an existing name: replace, ask, or rename?
- Where named selections live in the UI (the Selection panel, the target field, the Select group).
- The Restore toast replaces the selection bar: a tray open on the bar is lost with it; acceptable?
- Groups in the command menu: only for three or more commands?
- A target resolving in two structures (`ambiguous`): ask which, or fail with the hint?
- Who paints theme tiles on the person's structure (N previews), and are they cached per structure?
- Export: convert the number when the print unit changes? Keep the crop when the size changes (as fractions)? Does
  Download with Auto crop wait for the preview to settle? A maximum settle wait while an animation plays?
- `canvas.md`'s 12,000 × 8,000 example vs `export.image.maxPixels` (8,192²) vs views.md's 8,192 px a side: one moves.
- Stage pane: a single pane keeps its tab strip (no shift when a second arrives)? Closing a pane clears its mark,
  switching tabs keeps it: the rule for every pane? A plot at phone width: a sheet over the canvas or full height?
- Facts on a row: one line or two?
