# Struct\*: open items

- **Run ids in `plugin.events.command`** (HOVER, slice-1): a group's inner runs report their own run ids until
  `@molstar/ui`'s `CommandRun` has a parent link (slice-2).
- **Tasks and `@molstar/ui`'s runs** (CMD, slice-1): `models.tasks` takes parent and children from the runner's frames,
  so it needs no ui link; a task's Cancel finds its ui run as the newest of its command not yet a task's. A `runner` id
  (or the parent link) on ui's `CommandRun` would replace that lookup (slice-2, with the run-parent link).
- **Keys in `@molstar/ui`'s keymap** (CMD, slice-1): the plugin's keys are `core.behavior.keys`; ui's `Keymap`,
  `KeysModel` and the menu rows' caps still read a command's one `shortcut` and their own layers. The viewer feeds ui
  the plugin's keymap (`models.keys`), or ui takes several keys per command (slice-2).
- **`@molstar/ui`'s `LogEntry` gains `code`, `context`, `action`, `count`**: then the plugin's extras map goes
  (slice-2).
- **`struct.command.confirm-required`** back in the catalog once a destructive command raises it.
- **Per-args `coalesce` keys** (`representation.update`: one undo step per ref and path).
- **`@molstar/ui`'s commands pull 72 kB of `@molstar/core`** (linear algebra, color, zip) through `param-definition`: a
  lighter import path in core, a slice-2 lane with its own measurement (slice-1's GATE 1).
- **Selection followups (SEL)**: EC-261 (a hash-mismatched bundle in a measurement cell) first, then EC-277 (off-frame
  resolution with a task) and EC-272 (naming the extension); the focus surroundings drawn; a dev-mode assertion that the
  engine's selection matches the model; faster slow keywords (ligand, backbone, sidechain: precomputed per-residue flags
  need an engine change); ambiguity's `allowed` at the outcome's top level (a `CommandRefusal` field in ui).
- **Behaviors followups (BEHAVIORS-CODE)**: EC-390 for keys (a key naming a command the composition lacks) with
  `core.behavior.keys`; the code mocks' `config.scene.switch.focus`, `properties.autoAttach` and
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
  `particleLine`); the engine's rxjs on the hover path (the rxjs lane); the code mocks' `HoverState.lines`,
  `LabelProvider.core`, `LabelContext.loci`, `HighlightMark` and `registerHover` (the mock lane).
- **Volume streaming's in-flight abort** (ENGINE2, for the author): reachable only by a direct `unregister` or
  `dispose`; off and undo wait behind the read in the engine's state queue, and the engine's dispose does not unregister
  data-tree behaviors. A cancellable state update or data-tree disposal would be an engine change.
- **`check:workspace` in a fresh worktree** (slice-2's FIX): `registry-compare` and `composition-check` read built
  `lib/` (`plugin/core/lib/default-spec.js`, `extensions/backgrounds/lib/images/cells.jpg`); a build step in the check
  or a source mode for both is a decision.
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
  of `component.rename` the scene node's label stays stale (found by the state tree's tests, the scene's). +120 kB
  bound).
- **Extension host followups (EXTHOST)**: a MolViewSpec runtime extension through the registrar (the runtime has no
  registry of its own); `settings`, `labels`, `presets` and `loadActions` of a lazy or mounted extension (read once at
  creation: `struct.extension.not-applied`): the rule, slice 2: a lazy extension declares its settings area and label
  sources in its stub, or the composition refuses those parts on it; a menu model's field formats rebuilt when a part is
  removed (`MenuHost.remove` raises `version`, `onPart` is told only of additions); a stub command without a declared
  `effect` reports two outcomes from the menu or a key (the stub's and the replay's); a mounted stub's generated
  prefixes (declared only at creation); the code mocks' `owns` (the stub's `formats` and `session` in the code) and the
  stub commands' `params` and `effect`.
- **Places (EXTHOST; with slice-3's SCENE-OTHER)**: `PlacesModel` (built and tested in the plugin, imported by nothing:
  the viewer resolves its places itself) wired to the plugin and the viewer; a lazy viewer part's stub places (`when`,
  label) fed to it as stubs.
- **A particle list can't be renamed** (PARTICLES, 2026-11-27): the engine's list cell has no label param; a rename
  needs one there first.
- **`LazyStructExtension.preload` not built** (EXTHOST removed the unused field from the code; the design keeps it as a
  configuration item): load after `ready`, idle.
- **`models.session.summary`** with Home (FIX-B: the design follows the built `{placeholders, lastOpen}` until then;
  slice-4).
- **`selection.set-granularity`'s other gestures** with the toolbar's level sets (FIX-B: `select` only now).
- **Markdown link hover (enter, leave)** with the viewer's markdown host (FIX-B: click only now).
- **A root-only probe outside the package's program** (PUBLIC's review): `src/_test/api-root.ts` is checked inside the
  plugin's own project, where `/default`'s augmentations are in scope; a project of its own (`tsconfig.probe.json`,
  `noEmit`, referenced from the root `tsconfig.json`) would catch a root-only host needing a default-only name.
- **A loop override while viewing** (`snapshot.set-loop`, the playback bar's loop toggle; the author, 2026-11-26: "maybe
  can add it later").
- **The playback bar's host pieces live in the Storybook** (SCRUB2): `viewerSpec.playback.*` (`PlaybackOptions`: place,
  keepClip, expanded), `playbackPlace`, `playbackFold` (`layout.playback.expanded` through `settings.set`),
  `storyPlayback` and the reduced-motion follow (`setAutoplay`) are in
  `storybook/src/_stories/support/story-playback.tsx` until the viewer's spec; SHELL (slice-2) moves them into
  `@molstar/struct-viewer`.
- **v5's state actions without a command** (QA-FIDELITY, slice-2): AddTrajectory (a loaded model plus coordinates; only
  `state.apply` by name), Boxify volume streaming (the box made permanent: `volume.set-streaming`), and Explode, Unwind
  assembly, the structure's bounding box and theme strength (not loaded by the plugin). Owners: STATE-TREE, VOLUME,
  LOOKS' successors.
- **Focus: dim the rest** (FOCUS, slice-2): an engine "dim the rest" mode (dimming follows only selection marks);
  `dimRest` was dropped from the focus behavior until then (v5's focus never dimmed).
- **Hover allocation up about 4.2 kB a move** (INTERACT, slice-2): the hover perf cases "with the engine highlight" and
  "through the engine" read about +4,250 B per move already at d0b8b5481 (before INTERACT); find the merge that added it
  (`test:perf` hover case, bisect from HOVER's merge) and bring it back.
- **Every overlay follows the dismissal rule** (INTERACT, slice-2): Esc and a press outside close the topmost overlay;
  only the command menu is wired so far (cards, popovers next).
- **Snapshots' gaps against v5** (SNAPSHOTS, slice-2): a thumbnail captured on Add (`snapshots.image` reads one, nothing
  takes it); v5's play on load and the state server's list, fetch and remove (no plugin commands); a transition editor
  in the UI (`snapshot.set-transition` is in the command menu only); a ref that resolves to nothing not yet marked inert
  (EC-362).
- **Sequence's gaps** (SEQ-BAND, slice-2): one Sequence node for an ensemble group (EC-349, the spec defers it); v5's
  Everything mode (ligands and water in the band).
- **`packages/sequences` to be deleted** (the author, 2026-11-27; slice-4, with Prism): Struct\* and Prism move to seqx;
  a feature seqx lacks is added to seqx, never taken from `packages/sequences`.
- **Trim before the next raise** (slice-2's close, 2026-11-27): the plugin's minimal bundle is at +145.9 of +147 kB and
  the app's start at 4,914,127 of 4,930,000 B; the named trims are the eager reporting catalog (`reporting/codes.ts`,
  1,402 lines: its messages could load with the first report) and `behaviors/registry.ts` (806 lines). Owner: a TRIM
  lane in slice-4, or first the next lane that grows either bound.
- **Files past 800 lines** (`file-size`, slice-2's close): `features/clipping/index.ts` (806, CLIPPING-3's split,
  slice-4), `behaviors/registry.ts` and `reporting/codes.ts` (the trim above), the Storybook's
  `visual-language.stories.tsx` (1,287): each split or its reason in the baseline.
