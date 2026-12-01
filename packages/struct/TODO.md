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
- **Places, the rest (EXTHOST)**: lazy viewer parts past Scene's other rows (stub places for the other kinds); the shell
  wired to the places model's `open`, `close`, `active`, `grouped`.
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
- **Snapshots' gaps against v5** (SNAPSHOTS, slice-2): a thumbnail captured on Add (`snapshots.image` reads one, nothing
  takes it); v5's play on load and the state server's list, fetch and remove (no plugin commands); a transition editor
  in the UI (`snapshot.set-transition` is in the command menu only); a ref that resolves to nothing not yet marked inert
  (EC-362).
- **Sequence's gaps** (SEQ-BAND, slice-2): one Sequence node for an ensemble group (EC-349, the spec defers it); v5's
  Everything mode (ligands and water in the band).
- **`packages/sequences` to be deleted** (the author, 2026-11-27; slice-4, with Prism): Struct\* and Prism move to seqx;
  a feature seqx lacks is added to seqx, never taken from `packages/sequences`.
- **The band's shell workarounds** (SEQUENCE, slice-5): the seamless join is viewer CSS and the hover label is relayed
  from the band's pane; `@molstar/ui`'s shell should offer a seamless `top` view and a HoverLabel over more than one
  area, replacing both.
- **The Copies control** (SEQUENCE, slice-5; FIX-1, slice-6): an assembly's copies of a chain show as one row (`A ×60`)
  whose hover and selection reach every copy; a choice of one copy in the Sequence inspector is not built.
- **A lazy part's settings** (EXT-DATA, slice-6): the host doesn't apply a lazy extension part's `settings` (PDBe's and
  RCSB's autoAttach, showTooltip, server URL; their defaults equal v5's).
- **Stub-declared representations** (EXT-DATA, slice-6): a stub can't declare a representation, so RCSB's clashes are in
  the catalog only after RCSB loads (reachable meanwhile through its preset and `rcsb.show-clashes`); DNATCO's confal
  pyramids and NtC tube likewise (its presets and `dnatco.show`).
- **An inspector section's `when`** (EXT-ANALYSIS, slice-6): the viewer's `SectionPart` has no `when(node)` (the
  Inspector section place's contract), so SB NCBR's "Charges" section (its set select, its gradient legend) is not
  built; the set is `sb-ncbr.set-charge-set` in the command menu. A drawing colored by the charges before an undo of the
  set keeps its colors until drawn again.
- **Kinemage's rail tab** (EXT-ANALYSIS, slice-6): the `.kin` format is composed; the conditional tab "Kinemage" (views,
  frames, masters, groups with eyes, Next frame) is not, so those are not reachable in the Struct\* viewer yet.
- **The engine's shape representation in sessions** (EXT-ANALYSIS fix round, slice-6): no composition lists
  `shape-representation-3d`, so a session's shapes drawn by it (Kinemage's lists, SB NCBR's tunnels) open as
  placeholders. Listing it is not enough: its params depend on its input (`a.data.params`), so the session language
  reads them as `BaseGeometry`'s and refuses the session; it needs an open kind (a built-in's, with a reason).
- **The Tunnels row** (EXT-ANALYSIS, slice-6): SB NCBR's tunnels are the scene's root shapes (v5's); the design's Scene
  other row "Tunnels" (a list with label, type, color, eye, focus) is not built.
- **Model export's PDB** (EXT-ANALYSIS, slice-6): v5's model export is the built-in `export.models` (mmCIF, BinaryCIF, a
  ZIP for several; the Export card's Models section); the design's PDB format (the model-export extension's `to_pdb`,
  Prism's) is not offered: a format of the built-in's or an extension's section, the author's call.
- **Animation's v5 gaps** (SHELL, slice-5; F-ANIM-3): Unwind assembly, Spin structure and state interpolation need
  plugin `animation.*` commands.
