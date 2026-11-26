# Struct\*: open items

- **Run ids in `plugin.events.command`** (HOVER, slice-1): a group's inner runs report their own run ids until
  `@molstar/ui`'s `CommandRun` has a parent link (slice-2).
- **Tasks and `@molstar/ui`'s runs** (CMD, slice-1): `models.tasks` takes parent and children from the runner's frames,
  so it needs no ui link; a task's Cancel finds its ui run as the newest of its command not yet a task's. A `runner` id
  (or the parent link) on ui's `CommandRun` would replace that lookup (slice-2, with the run-parent link).
- **Keys in `@molstar/ui`'s keymap** (CMD, slice-1): the plugin's keys are `core.behavior.keys`; ui's `Keymap`,
  `KeysModel` and the menu rows' caps still read a command's one `shortcut` and their own layers. The viewer feeds ui
  the plugin's keymap (`models.keys`), or ui takes several keys per command (packages.md's row; slice-2).
- **`@molstar/ui`'s `LogEntry` gains `code`, `context`, `action`, `count`**: then the plugin's extras map goes
  (slice-2).
- **`struct.command.confirm-required`** back in the catalog once a destructive command raises it.
- **Per-args `coalesce` keys** (`representation.update`: one undo step per ref and path).
- **`@molstar/seqx-viewer` headless subpaths** allowed by the plugin's layer rule when SEQ adds them.
- **`@molstar/ui`'s commands pull 72 kB of `@molstar/core`** (linear algebra, color, zip) through `param-definition`: a
  lighter import path in core, a slice-2 lane with its own measurement (slice-1's GATE 1).
- **Selection followups (SEL)**: EC-261 (a hash-mismatched bundle in a measurement cell) first, then EC-277 (off-frame
  resolution with a task) and EC-272 (naming the extension); the focus surroundings drawn; a dev-mode assertion that the
  engine's selection matches the model; faster slow keywords (ligand, backbone, sidechain: precomputed per-residue flags
  need an engine change); ambiguity's `allowed` at the outcome's top level (a `CommandRefusal` field in ui).
- **Behaviors followups (BEHAVIORS-CODE)**: EC-390 for keys (a key naming a command the composition lacks) with
  `core.behavior.keys`; a lazy part's behavior overrides are checked against its stub but not applied (no lazy load yet:
  applied when the extension host loads it); the code mocks' `config.scene.switch.focus`, `properties.autoAttach` and
  `config.persist.restore.enabled` removed, `plugin.behaviors`'s `reset` worded as the person's layer forgotten,
  `@molstar/ui`'s group `scope` (the mock lane).
- **Canvas followups (CANVAS)**: `config.camera.framePadding` declared, not applied (the engine's reset frames the
  visible sphere; a padded frame needs the sphere first); an image waits for a lost context's restore
  (`config.canvas.contextRestoreTimeoutMs`); the device's backend, power preference, XR, frame-rate cap and drawing
  while hidden applied by the viewer; animations as providers on the clock port (the animation slice); streaming the
  crop and the PNG rows (the export's peak is about 3.1 frames, `peakBytes`); the PNG encoder (`features/export/png.ts`)
  is generic: a candidate for `@molstar/core` with a test; the 4V6X fixture for the heavy export bounds
  (`data/large/4v6x.bcif`, `node scripts/fetch-large-fixtures.mjs`); the image cases
  (`features/export/_test/ image-cases.ts`) run on Dawn, not yet on native GL (`gl` not installed here); a tile edge off
  the occlusion's 4×4 dither and quarter-depth lattice (8 px at its default half resolution) may differ where occlusion
  tiles: the grid could keep its edges on that lattice (the image pass; untested, as the cases' sizes are on it
  already).
- **Hover and events followups (HOVER)**: `plugin.events.session` and `.snapshot` emitted by their areas; `models.drag`
  and `models.input` (the drag in progress, the modifiers held); a particle's hover (`HoverState.particle`,
  `particleLine`); the engine's input observer takes a click slop option, so `config.interaction.clickSlopPx` reaches
  the canvas (slice-2, an engine change); the engine's rxjs on the hover path (the rxjs lane); the code mocks'
  `HoverState.lines`, `LabelProvider.core`, `LabelContext.loci`, `HighlightMark` and `registerHover` (the mock lane).
- **Loading followups (DATA)**: the engine's other hierarchy presets (unit cell, supercell, crystal contacts) at load; a
  load's `label` names the data cell, not the structure; AlphaFold DB by its API (the `afdb` template is pinned to
  `F1-model_v4`: a new version or fragment does not load); the MolViewSpec runtime's own chunk pulls shared modules'
  exports into the minimal entry (esbuild's splitting, about 4.5 kB gzipped: the minimal +127.7 kB with HOVER, over a
  +120 kB bound); a lazy part's formats marked `loaded` by the extension host (`FormatRegistry.markLoaded`).
- **Tools followups (TOOLS)**: a failed cell's retry (`state.update { force: true }`) removes and adds the cell back in
  one transient tree, since the builder's `setParams` skips equal params: a `retry(ref)` on `StateBuilder` would be the
  engine's own (an engine change, the author's word); the cut math (`placeCut`, `reshape`, twist) is Prism's and
  Struct\*'s, a copy in each: it belongs in `@molstar/core/util/clip` (ask before changing a public API); a cut's
  drawing (`clipping.show-cut`) is a `shape` node in the scene (the shape kind has no tags to skip it by); `move.start`
  takes `volume` and `particles` nodes whose `*.transform` commands the volume and particles features bring;
  `superposition.by-database` is unproven on a positive path (no example file has a SIFTS mapping); after `history.undo`
  of `component.rename` the scene node's label stays stale (found by the state tree's tests, the scene's).
