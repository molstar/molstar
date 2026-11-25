# Slicing: the order in which Struct\* is built

The author: "After we agree on the design, ux principles, etc, we should figure out how to split the implementation
into multiple slices." The designs are agreed (Gate 0, as recommended, configurable when in doubt;
[state.md](state.md)). This plan splits building them into slices, each a work folder of its own
(`execution/slice-<n>/`) with its plan, loop, lanes and gates from the method ([plan template](../../../_method/plan.md),
[loop](../../../_method/loop.md)); each slice's own plan is written from its row here when it starts. Agreed once, read
at every slice's start, re-planned by a dated line at the end.

Rules this plan follows:

- **Headless first, inside every slice**: a slice's plugin lanes land and gate before its view lanes, so each view binds
  a model and commands that already pass in Node ([packages.md](../../design/packages.md), Self-check;
  [composition.md](../../design/composition.md): our views are not privileged).
- **A view lands with its stories and twins and deletes its mock** ([storybook.md](../../design/storybook.md)); a slice
  that draws ends with the novice pass (manifest, Adaptations: "the novice pass is standing").
- **A `@molstar/ui` addition lands with the slice that first draws it**, as packages.md's additions table says, each
  with its spec section and stories under the UI group; an engine change is a lane of the slice that first needs it
  ([plugin-context.md](../../design/plugin-context.md), Consequences; [canvas.md](../../design/canvas.md), Consequences).
- **Budgets before code**: plugin-context.md's Performance budgets are fixed numbers at slice 0's gate; each slice
  measures the representatives of the paths it builds, against those numbers.
- **Specs move with the code**: a slice writes the `_spec` sections its designs' "In the specs" rows name, and takes
  those designs off `_checks/designs-in-specs.json`'s `pending` once all their rows are placed (slice 1 creates
  `packages/struct/plugin/_spec/README.md` and `packages/struct/viewer/_spec/README.md` with every section heading).

## The road

| Slice | Milestone (what a person or host can do at its close) | Designs it builds | Packages created or changed | Size (lanes) |
|---|---|---|---|---|
| `slice-0` | Nobody new: the engine wrapped headless is measured, its params round-trip as a session, the budgets are numbers; beside it, `@molstar/ui`'s "now" additions and the shared asset policy land | plugin-context (Guardrail 3, Consequences), session (spike line), security (reads listed), packages ("now" rows, core additions) | `@molstar/ui`, `@molstar/core` (`util/assets-policy`, `data/archive`), `@molstar/seqx-core` (imports from core); spike code on a throwaway branch | 3 |
| `slice-1` | A host creates the plugin in Node, loads 1CBS, runs commands, undoes, saves and reopens a session; the author opens `apps/struct-viewer`, loads an entry from Home (or `?pdb=`), sees it, picks rows in Scene, edits a representation in the inspector, undoes, runs a command from the menu, at desktop and phone width | plugin-context, composition, commands (core), session (core), formats (structures), scene-model, presets (model), security (policy, bounds, text), reporting (core), events (bridge), interaction (hover label), views (shell, stage, Home, Scene and inspector, command menu basic), ux-principles, visual-language | creates `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/struct-viewer-app`; changes `@molstar/ui`, `@molstar/plugin` (attach after load, settle counters), `@molstar/core/repr` (if needed), `@molstar/struct-storybook` | 12 |
| `slice-2` | Select, act, undo: the atom menu, the selection bar and panel (color layers, show as, components, measure), focus, the measure tool, one hover everywhere, the history and the log, the full command menu and keys | selection, interaction, events, commands (menu complete), reporting (tasks, log), ux-principles (matrix rows), themes (layers) | `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/ui` | 10 |
| `slice-3` | The sequence band linked both ways with 3D; SeqViewSpec files; trajectories and NMR models as frames with the trajectory bar | formats (SeqViewSpec, the structure adapter), views (Sequence band, Trajectory), features SEQ, TRAJ | `@molstar/struct-plugin` (`sequence`, `trajectory`), `@molstar/struct-viewer`, `@molstar/seqx-viewer` (headless subpath exports), `@molstar/ui` | 5 |
| `slice-4` | The look: color themes as painted tiles, quick settings, presets with pictures and saved presets, scene defaults and overrides, the palette and legend, Settings with Storage, the canvas settings card, Help with key remapping; the app keeps preferences | themes, presets (UI), canvas (look and device), persistence, views (Settings, Help, inspector quick section), commands (keys) | `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/ui` (storage adapter, form marks), app | 9 |
| `slice-5` | Extensions plug in: lazy stubs, the engine hook, every place; the stage pane; Model Archive (confidence, PAE pane) and the command language (Console) as the pattern | extensions, composition (lazy), views (stage pane, places), scene-model (extension kinds) | `@molstar/struct-plugin` (extension host), `@molstar/struct-viewer` (places), `packages/extensions/{model-archive,command-language}` (two entries each), `@molstar/ui` | 6 |
| `slice-6` | Stories and sessions: MolViewSpec files and their snapshots, the snapshot list and the Story card with safe links and audio; Save and Open as file actions, v5 sessions translated, the unknown-hosts prompt, remote states, share link, light restore, sessions kept in the browser | session (complete), formats (MolViewSpec), markdown, security (prompt, safe links), persistence (`sessions`), views (Snapshots, Story card) | `@molstar/struct-plugin` (`mvs`, `snapshots`, session v5), `@molstar/struct-viewer`, `@molstar/ui` (Markdown, `StepCard`) | 8 |
| `slice-7` | Volumes and scene tools: maps with levels and transfer functions, density streaming, particles, shapes, the unit cell, clipping and move handles, superposition, the state tree page | views (Volume, State tree, Selection's sections), scene-model, features VOL, PART, SHAPE, CLIP, MOVE, SUP, TREE | `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/ui` (number field with unit, disabled form) | 8 |
| `slice-8` | Make a figure: the export card (image, print size, crop, tiled past the device), the animation card on the plugin's clock, and the export extensions (geometry, models, video) | canvas (image path, animations), views (Export), extensions (exports) | `@molstar/struct-plugin` (`export`, `animation`), `@molstar/struct-viewer`, `@molstar/plugin` and `@molstar/graphics` (tiling, a clock), `packages/extensions/{geo-export,model-export,video-export}`, `@molstar/ui` | 6 |
| `slice-9` | Every other planned extension with a UI today in its place | extensions (supported, by place) | `packages/extensions/{anvil,assembly-symmetry,backgrounds,bond-orders,debug-helpers,dnatco,g3d,json-cif,kinemage,pdbe,rcsb,sb-ncbr,wwpdb,zenodo}` | 8 |
| `slice-10` | The late extensions, with no UI today: interactions, tunnels, connections, volume and segmentation with meshes | extensions ("in a late slice of their own") | `packages/extensions/{interactions,sb-ncbr,wwpdb,volumes-and-segmentations,meshes}` | 4 |
| `slice-11` | Hosts and the close: embedded, the compact height rule and side sheet, the custom element, two viewers on a page, parts mounted alone, every URL parameter, the accessibility sweep, the full novice pass with the core tasks timed | views (shell complete, parts), composition (element, several plugins), formats (URL), ux-principles (core tasks) | `@molstar/struct-viewer`, app, `@molstar/ui` (shell) | 6 |

`slice-9` may run beside `slice-6` to `slice-8` (Order, below); every other slice starts after the one before it closes.

## Per slice

Feature rows are [features.md](../../design/features.md)'s; a range is every planned row in it. "Gains" lists what
`@molstar/ui` ([packages.md](../../design/packages.md), additions table), `@molstar/core`, the engine and Seq\* gain.

### slice-0: the spike (headless, days, no UI)

- **Built**: nothing kept. The engine wrapped headless with the minimal spec; save then open of every built-in
  transformer's params (the ref ↔ id map; the non-JSON params listed, each with a serializer or "not saved"); the bare
  engine's startup, heap and bundle; the settle sources checked one by one ([plugin-context.md](../../design/plugin-context.md),
  Consequences; [session.md](../../design/session.md), Consequences); the reads that bypass the asset manager listed
  ([security.md](../../design/security.md): "slice 0 starts the list"); the cost of the constructed but unused managers.
- **Beside it, two lanes** (different packages, no shared file):
  - **UI-NOW**: `CommandManager.run(id, args, { signal, dryRun })` and concurrency by effect; the params form's field
    error; Back in a card's title bar; a reactive view title; `ActionFooter`'s disabled reason (packages.md, rows marked
    **now**; [commands.md](../../design/commands.md), Consequences 1–2; [visual-language.md](../../design/visual-language.md)).
  - **CORE-POLICY**: `policyAssets`, `AssetPolicy`, `ArchiveLimits` and the zip reader's bounds from Seq\* to
    `@molstar/core/util/assets-policy` and `@molstar/core/data/archive`; Seq\* imports them from there
    (packages.md, What `@molstar/core` gains; security.md, Consequences).
- **Gate**: the author agrees the Performance budgets as fixed numbers and each fallback's trigger as a separate
  threshold (Guardrail 3); `config.history.limit` and `maxCheckpointBytes` confirmed or changed (plugin-context.md,
  Configuration); the non-JSON params list; whether the engine's constructor needs a way to skip managers (plugin-context.md,
  Tensions: the author's call).
- **Measurements**: the baseline only (bare engine startup in Node, heap after startup, bundle gzipped).
- **Depends on**: nothing. **Beside it**: UI-NOW, CORE-POLICY.

### slice-1: open a structure

Two stages in one work folder, a gate between (Open for the author, 1).

- **Stage A, headless** (plugin lanes): `createStructPlugin`, the spec, `Core`, `Data`, `Scene`, `Structure`,
  `Component`, `Representation`, `Camera` as features with `Feature.with`; `MinimalStructPluginSpec()` complete and
  `DefaultStructPluginSpec()` as a skeleton listing the features built so far ([composition.md](../../design/composition.md));
  the engine spec, the bridge (the only rxjs, coalescing, zero subscriptions after dispose), ports with Node-safe
  defaults, settle, errors, lifetime, `attachCanvas` ([plugin-context.md](../../design/plugin-context.md)); commands as
  transactions with checkpoints, undo, the typed `plugin.api`, the conformance suite over the registry
  ([commands.md](../../design/commands.md)); the target reader with MolScript and PyMOL ([selection.md](../../design/selection.md),
  F-SEL-7 to 9, F-SEL-13, F-SEL-16, headless); the scene model and kind registry ([scene-model.md](../../design/scene-model.md));
  the presets model with wrapped engine presets ([presets.md](../../design/presets.md)); the session tree, save, open,
  clear, partial open ([session.md](../../design/session.md)); the format registry and loads of structures
  ([formats.md](../../design/formats.md)); the read policy, bounds, plain text, redaction ([security.md](../../design/security.md));
  the log, tasks, results and codes ([reporting.md](../../design/reporting.md)); `models.hover` and the label lines with
  their format ([interaction.md](../../design/interaction.md)); `testStructPlugin()`.
- **Stage B, views**: the shell (desktop and compact width), the stage and its chrome (toolbar's camera items, status
  column, glass mark, canvas ink), Home with its load actions and drop, Scene with the tree and the inspector (full form
  through the editor registry; the quick section's type strip, plain swatches until slice-4), the command menu (basic:
  search, run, the sentence), the hover label; `domPorts()`, `domCanvasHost`; the app with `compose.ts` and `?pdb=`
  ([views.md](../../design/views.md); [composition.md](../../design/composition.md), The app); the lint rule for
  visual-language's lint-able subset ([visual-language.md](../../design/visual-language.md), Consequences).
- **Rows**: F-LOAD-1…4, 9, 11, 13; F-HOME-1…3 (the annotation offer and remote states join later); F-SCENE-1…3, 5…7,
  9…11; F-STRUCT-1, 3, 5 (applying; the Preset menu's pictures in slice-4), 7, 8; F-COMP-4, 5; F-REPR-1, 2;
  F-FOCUS-6; F-HOVER-1 (3D and the scene tree); F-SHELL-1, 2, 4, 6…9 (compact by width), 11, 13…15; F-CANVAS-1, 4, 9,
  13; F-CMD-1, 2 (basic), 12, 15, 17…19; F-HIST-1, 4; F-LOG-3, 4; F-SESS-1, 3, 5, 6 and 2 headless; F-SEC-1, 3, 5, 6;
  F-URL-1; F-API-1…3, 8; F-COMPOSE-1…4, 7; F-THEME-1, 2; F-A11Y-1, 2 for its views. UI part for each but the headless
  ones named.
- **Gains**: `@molstar/ui`: the editor registry, the row for a param no editor claims, the safe inline-HTML parser
  (label lines in `html`), the per-element drop target (Home) (packages.md). `@molstar/core/repr`: a language built at
  run time and ids unique across a level, if the session language needs them (packages.md). Engine: attaching a canvas
  after load and detaching it; pending counters for settle where the engine has none (plugin-context.md,
  Consequences). Seq\*: nothing.
- **Gate (A)**: the code mocks' examples for the plugin (`examples/plugin-context.ts`, `composition.ts`,
  `session.ts`, `scene-model.ts`) compile against `@molstar/struct-plugin` instead of `../api`; the minimal composition
  draws, undoes and saves headless; every feature left out once still creates (composition.md, Consequences).
  **Gate (B)**: the author plays the app (open 1CBS from Home in two steps, by URL, by drop; pick a component; change its
  type in the inspector; undo); `Struct*/Viewer/Viewer/Minimal` and `Custom UI` with twins (views.md, A custom panel);
  `Mocks/Home` retired.
- **Measurements** (plugin-context.md, Performance): startup ≤ 1.5× bare and ≤ 400 ms (medium; heavy bound); heap ≤
  bare + 15 MB (heavy); bundle minimal ≤ 120 kB, default ≤ 350 kB over the engine (medium); scene derivation ≤ 1 ms at
  10,000 cells (quick), scaling to 100,000 (heavy); the inspector's full form in one frame, an edit re-rendering one
  field (medium; packages.md); checkpoint at 10,000 cells ≤ 50 ms, ≤ 20 MB (heavy); one model write per engine update
  (quick); the managers' subscription cost (Guardrail 3); the security bounds on the largest real sessions
  (security.md); a drop of ten files one step, the overlay allocating nothing per drag-over (formats.md, Consequences);
  a camera transition of 60 frames at 0 B from the plugin (canvas.md, Performance).
- **Depends on**: slice-0 (budgets, UI-NOW's `run`, CORE-POLICY). **Beside it**: nothing.

### slice-2: select, act, undo

- **Built**: the selection model (modes, picking level, extend, toggle, history, named), focus and its history, hover
  channels, marks, the click slop and the atom and canvas menus ([selection.md](../../design/selection.md),
  [interaction.md](../../design/interaction.md)); `plugin.events` complete ([events.md](../../design/events.md)); style
  layers as nodes, color by target compiled into a layer ([themes.md](../../design/themes.md)); components from targets;
  measurements and the measure tool; the selection bar and the Selection panel's built-in sections (layers, show as,
  make a component, measure and label, focus); the History panel and the Log; the command menu complete (sentence with
  completions, own forms, Options fold, groups, generated commands, prefixes as a mechanism, Open where it lives); the
  camera history; the busy overlay ([views.md](../../design/views.md), Selection, History and Log, Command menu;
  [commands.md](../../design/commands.md)).
- **Rows**: F-SEL-1…18; F-FOCUS-1…5, 8; F-HOVER-1…5; F-COMP-1…3; F-REPR-5, 11; F-MEAS-1…4; F-SCENE-4, 12, 13;
  F-STRUCT-2; F-CMD-2…11; F-HIST-3, 5; F-LOG-1, 2, 5; F-SHELL-12; F-CANVAS-14; F-API-4, 5.
- **Gains**: `@molstar/ui`: "N changed" and `Expandable` `meta`; paging past two levels; status tasks with parent and
  children; `LogEntry` `code`, `context`, `action`, `count`; `HistoryView`'s go-to, a step's target, the large-scene
  notice; the command menu's second control, long explanation, `not-found` vs `invalid`, hint and `field`, the group
  minimum and placement; the context menu's title row and per-item picture; `Choices` columns by width; the stage's
  bottom-row slots (the selection bar is their first user; packages.md says "slice (stage)", placed here).
- **Gate**: `Mocks/Selection` (its built-in sections; clipping, superposition and move stay as the mock's stories until
  slice-7), `Mocks/Commands`, `Mocks/History` retired; the interaction matrix's rows for an atom in both modes, empty
  canvas, a handle (the measure tool), a scene row, the selection summary, a layer row and a measurement row, each cell
  named by a test ([ux-principles.md](../../design/ux-principles.md), The interaction matrix); the core tasks "Color a
  chain" (3), "Show a ligand's surroundings" (1), "Measure a distance" (3), "Hide the solvent" (2) played.
- **Measurements**: the hover path at 0 B with no listener, one object with one (perf tier, 1cbs, 200 moves;
  plugin-context.md; interaction.md); keyword resolution on 1,000,000 atoms under a frame, toggles independent of the
  selection's size, marks coalesced (selection.md); marking a chain of a 1,000,000-atom structure in a frame (heavy,
  interaction.md); 64 layers on 10 representations of 4V6X in a frame (heavy, themes.md); label providers under 0.1 ms.
- **Depends on**: slice-1. **Beside it**: nothing.

### slice-3: sequence and frames

- **Built**: the `sequence` feature (lazy), the structure adapter (the first Mol\* adapter of the new Seq\*, a lane of
  its own, [formats.md](../../design/formats.md), Consequences), SeqViewSpec loading, the band, the Sequence node and
  its inspector, tracks and colors, one stack with Seq\*'s edits; trajectories (load, frames, playback, periodic boxes,
  models as frames) with the row and the canvas bar.
- **Rows**: F-SEQ-1…7; F-LOAD-5, 8; F-TRAJ-1…5; F-HIST-2; F-SCENE-2's Sequence group.
- **Gains**: Seq\*: subpath exports of `@molstar/seqx-viewer`'s headless modules (spec model, ports, structure link,
  headless `createSeqViewer`; packages.md, Layers). `@molstar/ui`: `TimelineRow`'s actions slot. The trajectory bar
  joins slice-2's bottom-row slots.
- **Gate**: `Mocks/Sequence` retired; the matrix row "a residue in the sequence band"; hover, selection and focus
  linked both ways on a two-chain fixture and a trajectory (formats.md).
- **Measurements**: `config.sequence.syncLimits.residues` (50,000) measured (formats.md, Configuration); the link's
  lookup table built once per structure (a guard at the size gate).
- **Depends on**: slice-2 (selection, focus, hover channels). **Beside it**: nothing (both touch the plugin's spec
  and bridge).

### slice-4: looks and settings

- **Built**: themes as providers with `applies`, painted previews, quick settings, the theme picker, the palette and
  legend, wiggle ([themes.md](../../design/themes.md)); the presets' UI: the Preset and Styles groups with pictures,
  keep-mine, saved presets ([presets.md](../../design/presets.md)); scene defaults and overrides (F-LOOK); custom
  properties' lifecycle and their inspector facts ([scene-model.md](../../design/scene-model.md)); look vs device, the
  canvas settings card, backend switch, XR ([canvas.md](../../design/canvas.md)); Settings, the stores, the Storage view,
  `browserStorage()` in the app, two tabs ([persistence.md](../../design/persistence.md)); Help, key remapping, canvas
  keys; tab hiding and the kept layout; built-in legends in the canvas overlay corners.
- **Rows**: F-REPR-3, 4, 6…10; F-LOOK-1…3; F-ANNOT-1; F-STRUCT-5 (its UI), 9; F-SCENE-14; F-CANVAS-5…8, 12, 15
  (built-in overlays); F-SET-1…3; F-STORE-1…3, 6, 7; F-CMD-13, 14; F-SHELL-5.
- **Gains**: `@molstar/ui`: a per-row changed mark and Use default; a select's choices with their own `when`;
  `SettingsView` meta and footer slots; several keys per command, bindings as a table, Help's keys by area and search;
  the command menu's row thumbnail and description; the storage adapter (packages.md says "slice (app)": placed here
  with its first reader, the Storage view; the app runs on memory storage until then).
- **Gate**: `Mocks/Presets`, `Mocks/Settings`, `Mocks/Help` retired, and `Mocks/Scene`'s inspector stories (quick
  section, extension theme aside); a preference survives a reload in the app; dark UI leaves the canvas unchanged.
- **Measurements**: previews under `config.themes.preview.budgetMs` (4 ms a frame); a pure preset's `build` on
  1,000,000 atoms' facts ≤ 16 ms (heavy; 10,000 quick); the default look of 1CBS and 4V6X within
  `config.canvas.frameBudgetMs` (heavy; canvas.md); facts of a 1,000,000-atom structure off the frame (scene-model.md).
- **Depends on**: slice-2 (layers, the menu's groups). **Beside it**: nothing.

### slice-5: the extension host and the two pattern extensions

- **Built**: lazy stubs, first-use load and replay, all-or-nothing failure, `engine` and `engineHook` with the
  registrar, session kinds and v5 translators per extension, mounting at runtime ([composition.md](../../design/composition.md),
  Lazy; [extensions.md](../../design/extensions.md)); every place of extensions.md's list (scene row with `opens`, stage
  pane, canvas overlay, tool mode, atom menu rows, Home import, export and selection sections, conditional tabs,
  toolbar items, prefixes, sequence tracks, editors, label lines), each tested once with a stand-in extension; the stage
  pane docked and floating ([views.md](../../design/views.md), The shell); **Model Archive** (F-EXT-MA-1…4) and the
  **command language** (F-EXT-CMDL-1…3), each with `src/struct-plugin.ts` and `src/struct-viewer.tsx`.
- **Rows**: F-COMPOSE-5, 6; F-LOAD-10, 12; F-SCENE-8; F-SHELL-16, 17; F-HOVER-2 (extensions' lines); F-EXT-MA-*,
  F-EXT-CMDL-*.
- **Gains**: `@molstar/ui`: a focused view claims Escape; a floating window's corner kept per pane; the `TextInput` key
  port, a completion listbox keeping the field's focus, a mono label and a marked part of a label (packages.md).
- **Gate**: `Mocks/StagePane`, `Extensions/Model Archive/Mock`, `Extensions/Command language/Mock` retired; the matrix
  row "a plot cell"; EC-220…229 named by tests (extensions.md, Consequences).
- **Measurements**: each lazy extension's chunk and the default composition's first load (the app's lazy list,
  composition.md, Configuration: "measured in the extension host's slice").
- **Depends on**: slice-3 (the confidence track), slice-4 (themes in the picker, settings sections). **Beside it**:
  nothing.

### slice-6: stories and sessions

- **Built**: `mvs` (MolViewSpec loading, options, extensions on or off), the snapshot list over the engine's snapshot
  manager (provisional, plugin-context.md, Guardrail 5), playback, transitions, the Story card, descriptions with the
  link table, the `link` channel, inline renderers, audio ([markdown.md](../../design/markdown.md)); sessions complete:
  archives, held files, Save and Save as as file actions, the v5 translator, the unknown-hosts prompt, safe links,
  remote states, share link, light restore, sessions kept in the browser ([session.md](../../design/session.md),
  [security.md](../../design/security.md), [persistence.md](../../design/persistence.md)).
- **Rows**: F-LOAD-7; F-SNAP-1…9; F-SESS-2 (its UI), 4, 7…10; F-SEC-2, 4; F-STORE-5; F-CMD-20 (mod+S, mod+shift+S,
  mod+O); F-HOME-1's remote states well.
- **Gains**: `@molstar/ui`: Markdown link states, focus and tap, an image's height bound; `StepCard` slots.
- **Gate**: `Mocks/Snapshots` retired; the matrix row "a snapshot row"; the core tasks "Save and reopen" (1 + 1) and
  "Share what I see" (2); v5 fixtures of each shape open with their reports.
- **Measurements**: session open of 2,000 cells and 20 steps ≤ 2 s in Node (heavy; plugin-context.md); save and
  translate at the same size (session.md).
- **Depends on**: slice-5 (extensions' session kinds and links). **Beside it**: slice-9.

### slice-7: volumes and scene tools

- **Built**: volumes and their representations, the levels control, the transfer function, color from another volume,
  density streaming ([views.md](../../design/views.md), Volume controls); particles as one area (F-PART-\*, the lazy
  feature, its rows, inspector and frames on slice-3's bar); shapes; the unit cell; clipping with its handles; move
  handles; superposition (the Selection panel's remaining sections); the state tree page and node selectors; transforms.
- **Rows**: F-LOAD-6; F-VOL-1…7; F-PART-\*; F-SHAPE-1; F-STRUCT-4, 6; F-CLIP-1…6; F-MOVE-1; F-SUP-1, 2; F-TREE-1, 2.
- **Gains**: `@molstar/ui`: a styled number field with its unit outside the form; a disabled form or field with its
  reason (its first user is the state tree; packages.md).
- **Gate**: `Mocks/Volume`, `Mocks/State tree`, the particles mock and `Mocks/Selection`'s remaining stories retired
  (the folder goes); the matrix rows "a level marker or curve point" and "a handle" (cuts, moves).
- **Measurements**: volume streaming's and the focus representation's settle counters (plugin-context.md, Settle);
  Entities of a 2,000-chain structure under a frame (scene-model.md).
- **Depends on**: slice-2 (Selection's slot), slice-3 (frames). **Beside it**: slice-9.

### slice-8: export and animation

- **Built**: the export model and card (Image | Animation, the frame previewed and outlined, resolution to
  `config.export.image.maxPixels` tiled past the device, format, crop, download and copy, print size and legend, the
  camera section, viewport state), one image path for screenshots, previews, video frames and headless images;
  animations as providers on the clock port ([canvas.md](../../design/canvas.md); [views.md](../../design/views.md),
  Export); geometry export, model export and video export (the Animation output) as extensions.
- **Rows**: F-EXPORT-1…12; F-ANIM-1…3; F-CMD-20 (mod+E); F-EXT-GEO-1, F-EXT-MODEL-1, F-EXT-VIDEO-1.
- **Gains**: `@molstar/ui`: a card's own width. Engine: tiling in the image pass (sub-frusta with overlap); a clock for
  the animation loop and Canvas3D (canvas.md, Consequences).
- **Gate**: `Mocks/Export` retired; the core task "Make a figure" (3); a tiled render equals an untiled one within one
  level a channel (canvas.md, Consequences).
- **Measurements**: an 8K PNG of 4V6X within its bound; a tiled render at 8,192² (render target capped at 4,096) under
  `maxPixels`' estimate (heavy; canvas.md).
- **Depends on**: slice-5 (outputs and sections). **Beside it**: slice-9.

### slice-9: extensions with a UI today

- **Built**, one lane per group of places (each extension's mock first, played at the slice's design gate, then its
  built view deleting it: extensions.md, Defaults, "each other extension's Mock comes with its slice"): rows and
  presets (Anvil, assembly symmetry), themes and providers (PDBe, RCSB, DNATCO, SB NCBR charges, bond orders),
  canvas and settings (backgrounds, debug helpers), formats and imports (wwPDB chemical components, G3D, JSON-CIF,
  Zenodo), a conditional tab (kinemage). Reads that bypass the asset manager move onto it in each lane (extensions.md).
- **Rows**: F-EXT-ANVIL-1, SYMM-1, BG-1, BOND-1, DEBUG-1, DNATCO-1, G3D-1, JSONCIF-1, KIN-1, PDBE-1, RCSB-1,
  SBNCBR-1, WWPDB-1, ZENODO-1.
- **Gate**: each extension's mock retired; every place in use by at least one real extension.
- **Measurements**: the default composition's bundle with every eager extension (≤ slice-1's default budget plus each
  extension's stated growth; kinemage lazy).
- **Depends on**: slice-5. **Beside it**: slice-6 to slice-8 (extension packages only; the app's `compose.ts` and the
  default viewer extensions list are hot files, Cross-cutting).

### slice-10: the late extensions (no UI today)

- **Built**: interactions (F-EXT-INTER-1), tunnels (F-EXT-SBNCBR-2), struct_conn connections (F-EXT-WWPDB-2), volume
  and segmentation with mesh streaming (F-EXT-VOLSEG-1, F-EXT-MESH-1), each with its mock first
  ([extensions.md](../../design/extensions.md), Intent: "in a late slice of their own").
- **Gate**: their mocks retired; the volume and segmentation mock's 3,000 segments in a virtualized list.
- **Measurements**: a 3,000-segment list renders and scrolls within a frame (medium).
- **Depends on**: slice-7 (volumes), slice-9 (the same packages' first entries). **Beside it**: slice-11's non-shell
  lanes.

### slice-11: hosts and the close

- **Built**: embedded; the compact height rule, side sheet and `sheet.height`; the collapsed toolbar and host button
  switches; the custom element; several viewers on a page, live canvases bounded; parts mountable alone; every URL
  parameter; the accessibility sweep over every view ([views.md](../../design/views.md);
  [composition.md](../../design/composition.md), Several plugins, The custom element).
- **Rows**: F-SHELL-9 (height), 10; F-CANVAS-2, 3; F-API-6, 7, 9; F-URL-2, 3; F-A11Y-1…6 (sweep).
- **Gains**: `@molstar/ui`: the shell's compact height rule, side sheet, `sheet.height`.
- **Gate**: `Mocks/Shell` retired (the last mock); `Struct*/Viewer/Viewer/Embedded`, `Two viewers`, `Headless image`;
  the app's smoke run in a browser (heavy; composition.md, Tests); the full novice pass (below).
- **Measurements**: every budget of plugin-context.md's table re-run on the default composition with every extension;
  the core tasks timed (ux-principles.md, Core tasks).
- **Depends on**: slice-1 to slice-10. **Beside it**: slice-10.

## Cross-cutting

### Hot files

The orchestrator's in every slice (the method's rule: lockfile, manifests, shared configs, the changelog folder, the
work folder): `pnpm-lock.yaml`, every `package.json` (exports maps, the `"./<dir>/_test/*": null` entries), `biome.json`,
`scripts/workspace/inventory.json`, the root `tsconfig.json`, `storybook/packages.ts`, `storybook/.storybook/preview.ts`
(the order), `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, `packages/struct/AGENTS.md`, the root `AGENTS.md`,
`.scaffolds/struct/_checks/*.json`, the slice's work folder ([packages.md](../../design/packages.md), Consequences: the
first five are slice-1's new hot files).

Owned by one lane at a time inside a slice (other lanes ask for their lines in their report):

| File | Owner |
|---|---|
| `packages/struct/plugin/src/engine/bridge.ts` | slice-1: the engine lane (plugin-context.md: "one lane owns it"); later: the lane whose feature adds a stream (slice-2 interaction, slice-3 sequence, slice-6 snapshots, slice-8 animation) |
| `packages/struct/plugin/src/spec.ts` (`DefaultStructPluginSpec`, the feature list) and the typed command map | slice-1: the composition lane; later the orchestrator, appending each lane's feature at merge |
| `packages/struct/viewer/src/spec.ts` (`DefaultStructViewerSpec`: tabs, toolbar, sections) | slice-1: the shell lane; later the orchestrator at merge |
| `apps/struct-viewer/src/compose.ts` | the orchestrator from slice-5 on (extensions' entries, lazy stubs) |
| `packages/struct/{plugin,viewer}/_spec/README.md` | slice-1 writes the skeleton; each lane writes only its own sections |
| `packages/ui/src/components/params/params-form.tsx` | one `@molstar/ui` lane per slice (slice-1 editor registry, slice-2 meta and paging, slice-4 marks, slice-7 disabled) |
| `packages/ui/src/shell/`, `stage/`, `commands/`, `status/`, `log/`, `history/` | the slice's one UI lane for that module |
| `packages/plugin/**`, `packages/graphics/**` | one engine lane a slice (slice-1 attach and counters, slice-8 tiling and clock) |
| `packages/seq/viewer/**` | slice-3's adapter lane only |

### The extensions' order

Model Archive and the command language first, in slice-5, with the host: between them they use the scene row with
`opens`, the stage pane, the atom menu, a sequence track, a canvas overlay, a conditional tab, palette prefixes and a
file format, so every later extension follows a place already proven ([extensions.md](../../design/extensions.md),
Defaults: the places are played in those two mocks). Then the export extensions with the export card (slice-8), the
rest with a UI today (slice-9), the ones with no UI today last (slice-10). Each extension gets its two entries in place
of its entries for the viewers being replaced, and its fetches onto the asset manager in its own lane.

### Mocks deleted with their built views

| Mock | Deleted by |
|---|---|
| `Mocks/Home` | slice-1 |
| `Mocks/Scene` | stories by slice: slice-1 (tree, lazy expand, type change), slice-2 (paging), slice-4 (inspector quick section), slice-5 (extension row with a fetch; the folder goes) |
| `Mocks/Commands`, `Mocks/History` | slice-2 |
| `Mocks/Selection` | slice-2 (built-in sections), slice-7 (clipping, superposition, move; the folder goes) |
| `Mocks/Sequence` | slice-3 |
| `Mocks/Presets`, `Mocks/Settings`, `Mocks/Help` | slice-4 |
| `Mocks/StagePane`, `Extensions/Model Archive/Mock`, `Extensions/Command language/Mock` | slice-5 |
| `Mocks/Snapshots` | slice-6 |
| `Mocks/Volume`, `Mocks/State tree`, the particles mock | slice-7 |
| `Mocks/Export` | slice-8 |
| each other extension's mock | the slice that builds it (8, 9, 10) |
| `Mocks/Shell` | slice-11 |

The Patterns pages stay: they are `@molstar/ui`'s look, not mocks ([storybook.md](../../design/storybook.md)).

### Changelog and breaking changes

- Each slice adds its entry files to `.v6/changelogs/`, one per section of the draft it touches (root `AGENTS.md`;
  `.v6/changelogs/AGENTS.md`): `struct-slice-<n>.md` (Struct\*), `ui-struct-slice-<n>.md` (`@molstar/ui`'s additions),
  and one per engine change (`plugin-attach-canvas.md` in slice-1, `plugin-tiled-image.md` and `plugin-clock.md` in
  slice-8). Written by the lanes in their reports, applied by the orchestrator. A fix that also applies to 5.x (found in
  the spike or an engine lane) also goes into `CHANGELOG.md`'s `[Unreleased]`.
- **`breaking-v6-changes.md` lines are due**: slice-0, if Seq\*'s policy exports move rather than re-export
  (CORE-POLICY); slice-0, `CommandManager`'s concurrency (several runs at once where one ran: behavior a consumer may
  rely on); slice-1, the engine's canvas attach if its signature changes; slice-8, the animation loop's clock and the
  image pass if their signatures change (plugin-context.md, Consequences: "an entry in breaking-v6-changes.md where it
  breaks"). The rxjs move is not on this road (below).

### The novice pass

Standing in every slice that draws (slice-1 to slice-11; manifest, Adaptations): after its last drawing lane, a light
agent plays a person in a visible browser with a task script per new view, in light and dark, desktop and phone; the
orchestrator reproduces each finding before placing it ([loop.md](../../../_method/loop.md), Gates). slice-11's pass is
the full one: the core tasks timed against ux-principles.md's counts, in both click modes, touch and keyboard-only on
`Struct*/Viewer/Viewer/Default` ([views.md](../../design/views.md), Open; [ux-principles.md](../../design/ux-principles.md),
Tensions: docked panels measured on a 1280 × 800 screen).

### Deferred and after

| Row or work | Trigger ([features.md](../../design/features.md) unless named) | Where it would go |
|---|---|---|
| F-REPR-12 size layers | the engine gains a size layer | a lane after slice-4, on the layers of slice-2 |
| F-CANVAS-10 several viewports of one scene | v6.x, after slice-1 | a work of its own after slice-11 (graphics: two cameras, one set of GPU objects) |
| F-CANVAS-11 a scene per view | 7.0 | not in v6 |
| F-CMD-16 agent tools, F-HIST-6 session record | the author asks | after slice-2 (the command surface complete), on `packages/ai` |
| F-SESS-11 export as MolViewSpec | after loading MolViewSpec ([session.md](../../design/session.md)) | a lane after slice-6 |
| F-STORE-4 recents | a view reads them ([persistence.md](../../design/persistence.md)) | with that view |
| F-EXT-JSONCIF-2 ligand editor, F-EXT-VOLTOOLS-1 volume tools, F-EXT-ORB-1 orbitals | an application needs it; the author asks ([extensions.md](../../design/extensions.md), Deferred) | an extension slice after slice-10; volume tools first designs a drawing place for all |
| The engine off rxjs | the viewer being replaced and its packages deleted ([events.md](../../design/events.md)) | a lane of its own after that removal, with the graphics hover path made allocation-free; the bridge file goes |
| The replacement list | each row's trigger ([plugin-context.md](../../design/plugin-context.md), Guardrail 5) | read at every slice's fold-back |

Dropped rows stay dropped: F-SHELL-3, F-COMPOSE-8.

## Open for the author

Each with a recommendation; "configurable when in doubt" applies to behavior, and every choice here is an order or a
split, so where a slice ships part of a behavior it uses the item the design already has, never a temporary flag
(slice-1's inspector honours `viewerSpec.inspector.commonThemes` with plain swatches until slice-4's painted tiles;
the annotation offer stays behind `config.annotations.offer` until slice-5's extensions bring annotations; the state tree
is off the rail by `viewerSpec.stateTree.onRail` as designed).

1. **Slice-1 is large** (the headless plugin and the first views). Recommended: one work folder, two stages with a gate
   between (headless, then views), so the author agrees the API once on running code before any view binds it.
   Alternative: two slices (`slice-1` headless, `slice-2` first UI), renumbering the rest.
2. **Home and compact width in slice-1.** Recommended: both: "Open a PDB entry" is Home's two steps
   ([ux-principles.md](../../design/ux-principles.md), Core tasks), and every later view is built and mocked at phone
   width, so the shell's compact sheet must exist first. Alternative: load by URL and the command menu only; compact in
   slice-11.
3. **Stories before volumes and export.** Recommended: slice-6 (MolViewSpec and sessions) before slice-7 and slice-8:
   loading MolViewSpec is a core use and sessions round out what slice-1 started. Alternative: export (slice-8) first,
   for figures sooner.
4. **slice-9 beside slice-6 to slice-8** (a second open work folder, its lanes counted in the same lanes-at-once
   limit). Recommended: yes, it touches only extension packages and the storybook's extension stories; the orchestrator
   owns `compose.ts`. Alternative: strictly in sequence.
5. **Mocks retired by story** when a mock spans slices (`Mocks/Scene`, `Mocks/Selection`). Recommended: a slice
   deletes the stories its built view covers; the folder goes with the last (storybook.md: "the change that lands a
   built view deletes its mock"). Alternative: keep the whole folder until its last part lands.
6. **Before slice-1**: the names the code mocks invented (`TargetInput`, `CommandManagerRun`, `PlaceContext`,
   `SceneComponent`, `ManualClock`, …; [state.md](state.md)) renamed or kept, since slice-1 freezes them in a public
   API; and Seq\*'s `queries` module moved into the shared principles package
   ([selection.md](../../design/selection.md), Consequences) before slice-1's target reader. Recommended: both at
   slice-0's gate.
7. **Where UI-NOW and CORE-POLICY run.** Recommended: as lanes of slice-0's work folder, beside the spike (packages.md:
   "a lane before slice 1"). Alternative: a small work of their own.

<!-- Re-plans, one dated line each, appended here. -->
