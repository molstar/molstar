# Review 1, phase 1: what the phase-2 files need (2026-11-24)

Phase 1 revised plugin-context, session, scene-model, presets, events, packages, security, persistence, composition,
canvas and reporting for the author's A1 to A3 and the fixes on headless defaults, public types, configuration,
undo, performance, tests and bulk data. The phase-2 files follow from these decisions; each line below is a change
one of them needs.

## Decisions now stated once (refer, don't restate)

- **A1, the truth for `data`**: the engine's state tree; the session tree is its serialized form (written at save,
  built at open; refs ↔ repr ids mapped at the edge). The plugin's own levels (selections, view, snapshots, sequences,
  looks, layers, the palette) are repr-native. Owner: session.md, "The engine's tree is the truth for `data`".
- **Commands and undo**: a commit is one engine transaction with a checkpoint (the engine's tree snapshot plus the
  plugin levels' revisions); `dryRun` for pure commands; previews and drags as overlays under `config.preview.maxAtoms`;
  `view` and `read` runs go beside a running commit, commits queue. **The undo table** (what is undone and what is
  not) is in plugin-context.md, "Commands and undo". Owner: plugin-context.md.
- **Public types**: `StructPlugin` and `plugin.models` (one table, each model with its owning draft) in
  plugin-context.md; `StructPluginSpec`, `StructPluginOptions`, `StructFeature` (now with `transformers`, `targets`
  {`languages`, `keywords`}, `labels`, `events`, `properties`), `StructExtension` (`version`, `engine`, `engineHook`),
  `StructViewerExtension` (`places`, `editors`, `forms`) and `StructCommand` (`effect`, `safe`, `cancellable`,
  `reshapes`, `view`, `dryRun`, `coalesce`, `needs`, `record`) in composition.md. `plugin.commands` is `@molstar/ui`'s
  `CommandManager` itself, not a wrapper.
- **Configuration convention**: `config.<area>.<item>` (plugin spec), `viewerSpec.<area>.<item>` (viewer spec),
  `options.<port>` (ports). `config.history.limit` and `config.history.maxCheckpointBytes` are plugin-context.md's;
  `config.session.maxHeldBytes` session.md's (security.md refers to it); query languages and their default
  selection.md's; `config.reporting.tasks.showAfterMs` reporting.md's.
- **Headless defaults**: the plugin's ports default to a manual clock, bytes returned, memory storage, no canvas;
  `domPorts()` and `domCanvasHost()` and `browserStorage()` are `@molstar/struct-viewer`'s; key scoping to a DOM
  subtree is the viewer's.
- **A2**: one bridge file (`src/engine/bridge.ts`) is the only rxjs in Struct\*; the engine moves later.
- **A3**: wrapped presets apply for real (no hover preview; pure presets preview); attaching a canvas is valid only
  before the first load until the engine change lands (`struct.view.attach-after-load`); highlight channels share the
  one 3D highlight mark in v6 (their colors only on 2D surfaces); the read policy is a policy-checking asset manager,
  the origin from the command's scope, reads that bypass the manager listed and kept away from `url`/`file` origins
  until moved; tiled export, a clock for the animation loop and settle counters are engine changes.
- **Locations in messages are redacted** (security.md, Errors, {#redact-locations}).

## Per file

**commands.md**
- `plugin.commands` is the `CommandManager` (drop any `StructCommands` wrapper); `run(id, args, { signal, dryRun })`
  and the concurrency rule (plugin-context.md, Commands and undo) replace their local statements.
- The effects table: point "undone" at the undo table; the snapshot list's edits are **not** undone (fix the row that
  makes them a commit); `session.open` and `session.clear` are undoable (one step); `settings.set` on device
  preferences no step, the look's edits (`canvas.set`) a commit.
- `StructCommand`'s fields as composition.md defines them (`safe` lives on the definition).
- Configuration rows to the convention (`viewerSpec.menu.browseDelayMs`, `viewerSpec.menu.optionsOpen`, …); drop its
  own history row (refer to `config.history.limit`).
- Add commands phase 1 introduced or named: `camera.back` (the camera history), `storage.list|forget|clear`,
  `session.save({ to: 'storage' })`, `session.open({ from: 'storage' })`, `session.restore-light`,
  `preset.save-current|remove-saved|export`, `scene.visibility` if not listed.

**views.md**
- Configuration rows to `viewerSpec.<area>.<item>`; `export.image.maxPixels` is `config.export.image.maxPixels`
  (8,192², 256 MB as RGBA) and the size list may pass the device's limit only by tiling.
- The structure menu's Preset group: wrapped presets have no hover preview (thumbnail and description only).
- The stage attaches its canvas before the first load (until the engine change); the viewer passes `domPorts()`.
- The Storage view: the plugin keeps nothing by default; the app's `browserStorage()`.

**ux-principles.md**
- Rename `tasks.showAfterMs` to `config.reporting.tasks.showAfterMs` where it remains; refer `history.limit` to
  `config.history.limit`; previews under `config.preview.maxAtoms`, pure presets only.
- The undo grammar points at plugin-context.md's undo table (opening a session undoable; camera, selection, focus,
  snapshot steps not; their own histories).

**interaction.md**
- Highlight channels: one 3D highlight mark and one color in v6 (priority picks the target); per-channel colors only
  on 2D surfaces; per-channel 3D colors an engine change, later.
- The hover allocation guard covers the plugin's part (from the engine's hover event on); the hover state computes its
  target and label lazily, only when read; the engine's own per-tick allocations are graphics work in the rxjs lane.

**selection.md**
- The live selection and focus are written **through the engine's selection and focus managers** (adapters): the
  engine's select behavior re-applies marks from its manager on every representation rebuild.
- It owns the query languages' list and the default language (features says PyMOL, selection MolScript: settle one).
- A bundle past `config.session.inlineMaxBytes` is written to a session as an asset.

**themes.md**
- Style layers are plugin-owned `struct:layer` nodes (not transformers), serialized from the plugin's `looks` model and
  compiled into the engine's layer cells; the engine has no **size** layer transform (overpaint, transparency,
  emissive, substance, clipping, wiggle and theme strength only): drop size or list it as an engine addition.

**extensions.md**
- The extension shapes as composition.md defines them (`StructExtension`: `engine`, `engineHook`, `session.translate`,
  `presets`, `labels`, `events`; `StructViewerExtension`: `places`, `editors`, `forms`).
- Extensions whose reads bypass the asset manager (validation reports, other services fetched directly) are listed in
  their sections with "moved onto the manager in its lane".
- Wrapped presets of extensions (membrane, quality, NtC, chemical components): no hover preview.

**formats.md**
- Loads run in a command scope carrying their origin; the policy-checking manager judges every read.
- The plugin imports seqx-viewer's headless modules (the spec model, the ports, `StructureSide`, `createSeqViewer`
  headless) by path (packages.md).
- The MolViewSpec runtime writes the engine's tree directly (fine under A1) and its snapshot list (session.md, provisional).
- A canvas attached before the first load (plugin-context.md, Lifetime).

**storybook.md**
- Stories create plugins with `testStructPlugin()` (headless twins) or `domPorts()` (the viewer); one plugin per file in
  the quick lane.

**features.md**
- F-HIST-*, F-SNAP-*: the undo table (the snapshot list's edits not undone; opening a session undoable); the history
  budget is `config.history.limit` plus `config.history.maxCheckpointBytes` (the "size budget" of F-HIST-4 stays, now
  in bytes).
- F-STRUCT-5: wrapped presets apply for real, no hover preview; pure ones preview.
- F-STORE-*: the plugin keeps nothing; the app's `browserStorage()`.
- New rows to consider: a dry run of a command (F-CMD), the camera history (`camera.back`, F-FOCUS or F-CANVAS),
  locations redacted in messages (F-SEC).

**edge-cases.md**
- EC-135 (undo restores the current snapshot): wrong under the undo table (applying a step is viewing) — fix.
- EC-132 and F-HIST-4: the byte bound is `config.history.maxCheckpointBytes`.
- New cases to add: a canvas attached after a load before the engine change (`struct.view.attach-after-load`); a
  `file`-origin load whose feature still reads outside the manager (unavailable, with the reason); the history's byte
  bound reached (oldest checkpoints dropped, said once); settle timing out on a named source; a wrapped preset hovered
  (no preview); a location with a token in a failure message (redacted).

**README.md**
- Questions: A1 to A5 decided (strike them); new: the engine changes (attach after load, a clock, tiled export, settle
  counters); the plugin importing seqx-viewer's headless modules; the undo table; the history's byte bound; drop the
  stale `@molstar/ui` commands-index question.
