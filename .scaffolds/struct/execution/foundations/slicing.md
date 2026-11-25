# Slicing: the order in which Struct\* is built

The author: "After we agree on the design, ux principles, etc, we should figure out how to split the implementation
into multiple slices." The designs are agreed (Gate 0, as recommended, configurable when in doubt;
[state.md](state.md)). This plan splits building them into slices, each a work folder of its own
(`execution/slice-<n>/`) with its plan, loop, lanes and gates from the method ([plan template](../../../_method/plan.md),
[loop](../../../_method/loop.md)); each slice's own plan is written from its row here when it starts. Agreed once, read
at every slice's start, re-planned by a dated line at the end.

**Batched by layer**: each slice builds one layer of every area at once, its lanes fanned out wide against a fixed
contract, instead of thin vertical slices one after another. The author, on the first draft's twelve vertical slices:
"for slicing, can we batch things more effectively?" The contract exists before code:

| Contract | Where | Fixes what |
|---|---|---|
| The public API as types | the code mocks, `packages/struct/storybook/src/_stories/design/code/api/` ([storybook.md](../../design/storybook.md)) | every model, command and port a lane builds or binds |
| The extension places | [extensions.md](../../design/extensions.md) | what the host gives and an extension takes |
| The look and every view | the Patterns pages and every view's mock (the visual contract; [views.md](../../design/views.md), [visual-language.md](../../design/visual-language.md)) | what each view lane draws |

With the contract frozen, the lanes of one layer touch disjoint folders and depend on the API, not on each other;
serial vertical slices waste that.

Rules this plan follows:

- **Headless first, across slices**: the whole plugin lands and gates (slice-1) before any view binds it (slice-2), so
  each view binds models and commands that already pass in Node ([packages.md](../../design/packages.md), Self-check;
  [composition.md](../../design/composition.md): our views are not privileged).
- **Lanes at once**: the limit is the author's line in each slice's `loop.md` ([loop.md](../../../_method/loop.md), Lanes
  at once); this plan assumes the author's last word, **three** (Seq\*'s loops, 2026-11-22: "we can run up to 3 lanes in
  parallel now"). A slice with more lanes runs them in **waves** of at most three inside the slice, ordered by
  dependency; every agent counts (reviewers, fix rounds, the novice pass).
- **Stages by dependency, waves by the limit**: a stage is what must merge before the next can start (a gate may sit
  between); a wave is only the limit at work, its lanes free to start as soon as a seat opens.
- **One owner per hot file per stage** (Cross-cutting, Hot files); other lanes ask for their lines in their report.
- **A view lands with its stories and twins and deletes its mock** ([storybook.md](../../design/storybook.md)); a slice
  that draws ends with the novice pass (manifest, Adaptations: "the novice pass is standing").
- **Budgets before code**: plugin-context.md's Performance budgets are fixed numbers at slice-0's gate; each slice
  measures the representatives of what it builds against them, each in its test lane (root `AGENTS.md`, Tests).
- **Specs move with the code**: a slice writes the `_spec` sections its designs' "In the specs" rows name and takes
  those designs off `_checks/designs-in-specs.json`'s `pending` once all their rows are placed (slice-1 creates
  `packages/struct/plugin/_spec/README.md`, slice-2 `packages/struct/viewer/_spec/README.md`, each with every heading).

**The trade-off**: nothing runs in the real app until slice-2's gate. Mitigated by slice-1's gate: **the mocks run on
the real plugin** (each mock's fake plugin swapped), so the author sees real data, real commands and real undo in every
view's mock before any built view exists. A thin "walking skeleton" inside slice-1 is the alternative (Open for the
author, 1).

## The road

| Slice | Milestone (what a person or host can do at its close) | Designs it builds | Packages created or changed | Size (lanes, waves of 3) |
|---|---|---|---|---|
| `slice-0` | Nobody new: the engine wrapped headless is measured and the budgets are numbers; `@molstar/ui`'s "now" rows and the asset policy in core land; the API's names are the author's and frozen | plugin-context (spike), session (spike line), security (reads listed), packages ("now" rows, core additions), selection (the `queries` module), the code mocks (names) | `@molstar/ui`, `@molstar/core` (`util/assets-policy`, `data/archive`), `@molstar/seqx-core` (imports from core), `.scaffolds/principles/` (`queries`); spike code on a throwaway branch | 5 (2 waves) |
| `slice-1` | A host creates the whole plugin in Node: loads structures, volumes, particles, MolViewSpec and SeqViewSpec, selects, runs and undoes every command, saves and reopens a session (v5 translated), exports an image headless (tiled); the author plays **every mock on the real plugin** | plugin-context, composition, commands, session, formats, scene-model, presets, themes (models), selection, interaction, events, reporting, canvas (headless), security, persistence (models), markdown (model), extensions (host, headless) | creates `@molstar/struct-plugin`; changes `@molstar/plugin` and `@molstar/graphics` (attach after load, settle counters, tiling), `@molstar/seqx-viewer` (headless subpath exports), `@molstar/core/repr` (if needed), `@molstar/struct-storybook` (mocks on the real plugin) | 18 (6 waves) |
| `slice-2` | The author opens `apps/struct-viewer` and uses every view: load, scene and inspector, select and act, history and log, looks, settings and storage, help, snapshots and the Story card, export an image, the sequence band, volumes, particles, the state tree, the command menu, at desktop and phone width | views (shell, stage, every view), ux-principles, visual-language, the UI parts of every design slice-1 built, persistence (storage adapter), composition (the app) | creates `@molstar/struct-viewer`, `@molstar/struct-viewer-app`; changes `@molstar/ui` (every "slice" row of packages.md), `@molstar/struct-storybook` (mocks deleted) | 17 (6 waves) |
| `slice-3` | Extensions plug in: Model Archive and the command language as the pattern, then every planned extension with a UI today; figures with animation and video, geometry and model export | extensions (first version, by place), canvas (animations, the clock), views (Export's Animation) | `packages/extensions/{model-archive,command-language,geo-export,model-export,video-export,anvil,assembly-symmetry,backgrounds,bond-orders,debug-helpers,dnatco,g3d,json-cif,kinemage,pdbe,rcsb,sb-ncbr,wwpdb,zenodo}` (two entries each), `@molstar/plugin` (a clock), `@molstar/ui` (Console's rows), app `compose.ts` | 9 (3 waves) |
| `slice-4` | Hosts and the close: embedded, compact height and the side sheet, the custom element, two viewers on a page, parts mounted alone, every URL parameter; the late extensions; the accessibility sweep; every budget at full size; the full novice pass with the core tasks timed | views (shell complete, parts), composition (element, several plugins), formats (URL), extensions (late), ux-principles (core tasks) | `@molstar/struct-viewer`, app, `@molstar/ui` (shell), `packages/extensions/{interactions,sb-ncbr,wwpdb,volumes-and-segmentations,meshes}` | 8 (3 waves) |

Every slice starts after the one before it closes; slice-3 may start beside slice-2's last waves (Open for the author, 2).

## Per slice

Feature rows are [features.md](../../design/features.md)'s; a range is every planned row in it; particles are one area,
F-PART-\*. "Gains" lists what `@molstar/ui` ([packages.md](../../design/packages.md), additions table), `@molstar/core`,
the engine and Seq\* gain. packages.md's slice column is read as: **now** → slice-0; every other row → the slice-2 lane
that first draws it (named below); the inline-HTML parser moves forward to slice-0.

### slice-0: the spike and everything before the API freezes (days)

| Wave | Lane | Model | Builds |
|---|---|---|---|
| 1 | SPIKE | strong | nothing kept: the engine wrapped headless with the minimal spec; save then open of every built-in transformer's params (the ref ↔ id map; the non-JSON params listed, each with a serializer or "not saved"); the bare engine's startup, heap and bundle; the settle sources checked one by one; the reads that bypass the asset manager listed; the cost of constructed but unused managers ([plugin-context.md](../../design/plugin-context.md), Consequences; [session.md](../../design/session.md); [security.md](../../design/security.md): "slice 0 starts the list") |
| 1 | UI-NOW | strong | `CommandManager.run(id, args, { signal, dryRun })` with concurrency by effect (`view`, `transient`, `read` beside a commit; commits queue); the params form's field error; Back in a card's title bar; a reactive view title; `ActionFooter`'s disabled reason; the safe inline-HTML parser for label lines in `html` (packages.md, rows marked **now**; [commands.md](../../design/commands.md), Consequences 1–2; [interaction.md](../../design/interaction.md); [visual-language.md](../../design/visual-language.md)) |
| 1 | NAMES | strong (review) | the names the code mocks invented (`TargetInput`, `CommandManagerRun`, `PlaceContext`, `SceneComponent`, `ManualClock`, …; [state.md](state.md)) listed with a recommendation each, asked of the author, applied to `code/api/` and the drafts' examples; the API frozen at the gate |
| 2 | CORE-POLICY | fast | `policyAssets`, `AssetPolicy`, `ArchiveLimits` and the zip reader's bounds from Seq\* to `@molstar/core/util/assets-policy` and `@molstar/core/data/archive`; Seq\* imports them from there (packages.md, What `@molstar/core` gains; security.md, Consequences) |
| 2 | QUERIES | fast | Seq\*'s `queries` module moved into the shared principles package, the manifest's Modules row added ([selection.md](../../design/selection.md), Consequences; manifest, The project's own) |

- **Gate**: the author agrees the Performance budgets as fixed numbers and each fallback's trigger as a separate
  threshold (Guardrail 3); `config.history.limit` and `maxCheckpointBytes` confirmed or changed (plugin-context.md,
  Configuration); the non-JSON params list; whether the engine's constructor needs a way to skip managers
  (plugin-context.md, Tensions); **the API frozen**: every invented name kept or renamed, `code/api/` compiles, its
  examples with it.
- **Measurements**: the baseline only (bare engine startup in Node, heap after startup, bundle gzipped); UI-NOW's
  `run` in quick tests (concurrency by effect, a commit queued behind a commit).
- **Depends on**: nothing.

### slice-1: the whole headless plugin

One lane per area over the frozen API; every lane's tests in Node. Stage A builds what every area binds; stage B the
areas, in waves; stage C swaps the mocks onto the plugin.

| Stage, wave | Lane | Builds | Rows (plugin part) |
|---|---|---|---|
| A, 1 | ENGINE | the engine spec, the bridge (the only rxjs, coalescing, zero subscriptions after dispose), ports with Node-safe defaults, settle and its pending counters, attaching a canvas after load and detaching it ([plugin-context.md](../../design/plugin-context.md), [events.md](../../design/events.md)) | F-CANVAS-1, 4, 9, 13; F-API-1…3 |
| A, 1 | CORE | `createStructPlugin`, the spec, `Feature.with`, `MinimalStructPluginSpec()`, `DefaultStructPluginSpec()` as the feature list, errors, lifetime; the command runner: transactions with checkpoints, undo, the typed `plugin.api`, the conformance suite over the registry; the log, results and codes; `testStructPlugin()` ([composition.md](../../design/composition.md), [commands.md](../../design/commands.md), [reporting.md](../../design/reporting.md)) | F-COMPOSE-1…4, 7; F-API-4, 5, 8; F-HIST-1, 3…5; F-LOG-1…5 |
| A, 1 | SCENE | the scene model and kind registry; `Data`, `Scene`, `Structure`, `Component`, `Representation`, `Camera` as features; custom properties' lifecycle and facts ([scene-model.md](../../design/scene-model.md)) | F-SCENE-\*, F-STRUCT-1…9, F-COMP-\*, F-REPR-1…11 |
| B, 2 | SESS | the session tree, save, open, clear, partial open, archives, held files, the v5 translator; the snapshot list over the engine's manager (provisional, Guardrail 5), playback, transitions, the descriptions' link table and `link` channel ([session.md](../../design/session.md), [markdown.md](../../design/markdown.md)) | F-SESS-1…10, F-SNAP-1…9 |
| B, 2 | LOOK | presets with wrapped engine presets, keep-mine, saved presets; themes as providers with `applies`; style layers as nodes, color by target compiled into a layer; scene defaults and overrides ([presets.md](../../design/presets.md), [themes.md](../../design/themes.md)) | F-LOOK-1…3, F-ANNOT-1, F-STRUCT-5 (presets) |
| B, 2 | SEL | the selection model (modes, picking level, extend, toggle, history, named), the target reader with MolScript and PyMOL (on `queries`), focus and its history, hover channels, marks, `plugin.events` complete, `models.hover` and the label lines with their format, components from targets, measurements ([selection.md](../../design/selection.md), [interaction.md](../../design/interaction.md), [events.md](../../design/events.md)) | F-SEL-\*, F-FOCUS-\*, F-HOVER-\*, F-MEAS-\* |
| B, 3 | DATA | the format registry; loads of structures, trajectories (frames, playback, periodic boxes, models as frames), MolViewSpec (options, extensions on or off, onto SESS's snapshots) ([formats.md](../../design/formats.md)) | F-LOAD-\*, F-TRAJ-\*, F-HOME-1…3 (the load commands) |
| B, 3 | SEQ | the `sequence` feature (lazy), the structure adapter, SeqViewSpec loading, Seq\*'s headless subpath exports, the link with 3D both ways, one stack with Seq\*'s edits (formats.md, Consequences; split from DATA for `packages/seq/viewer/**`) | F-SEQ-\* |
| B, 3 | SEC-STORE | the read policy, bounds, plain text, redaction, the unknown-hosts prompt's model, safe links; the stores on memory storage, preferences, sessions kept ([security.md](../../design/security.md), [persistence.md](../../design/persistence.md)) | F-SEC-\*, F-STORE-1…3, 5…7, F-SET-1…3 |
| B, 4 | CMD | the command menu's model (the sentence with completions, own forms, groups, generated commands, prefixes as a mechanism), keys and bindings, tasks with parent and children, `plugin.runTask`, the busy state (commands.md, reporting.md) | F-CMD-1…15, 17…20 |
| B, 4 | CANVAS | look vs device, the camera and its history, one image path for screenshots, previews, video frames and headless images; the export model (resolution to `config.export.image.maxPixels`, crop, print size, viewport state); tiling in the engine's image pass ([canvas.md](../../design/canvas.md)) | F-CANVAS-\* (headless), F-EXPORT-1…12 |
| B, 4 | VOL-PART | volumes and their representations, levels, the transfer function, color from another volume, density streaming; particles as one area (the lazy feature, lists, targets, frames on the trajectory model, representations, source form) | F-VOL-\*, F-PART-\* |
| B, 5 | TOOLS | shapes, the unit cell, clipping, move, superposition, transforms, the state tree's model and node selectors | F-SHAPE-1, F-CLIP-\*, F-MOVE-1, F-SUP-\*, F-TREE-\* |
| B, 5 | EXT-HOST | lazy stubs, first-use load and replay, all-or-nothing failure, `engine` and `engineHook` with the registrar, session kinds and v5 translators per extension, each place's contract as a model, tested with a stand-in extension ([extensions.md](../../design/extensions.md); composition.md, Lazy) | F-COMPOSE-5, 6; F-LOAD-10, 12 |
| B, 5 | MOCK-ADAPTER | the real plugin in the Storybook: a `support/` module that creates it in the browser with a fixture set, beside `support/fake-plugin.ts` | — |
| C, 6 | MOCKS-1, MOCKS-2 (fast) | each mock's fake plugin swapped for the real one, by halves of `_stories/mocks/` and `_stories/extensions/`; a mock needing what the API lacks is a drift note, never a reach-around; `support/fake-plugin.ts` deleted with the last | — |
| C, 6 | EXAMPLES (fast) | `code/examples/` import `@molstar/struct-plugin` instead of `../api`; the `api/` types the package now exports deleted | — |

- **Gains**: `@molstar/ui`: nothing (slice-0's `run` is used). `@molstar/core/repr`: a language built at run time and ids
  unique across a level, if the session language needs them (packages.md). Engine: attach after load, pending
  counters, tiling with sub-frusta and overlap (plugin-context.md, canvas.md, Consequences). Seq\*: headless subpath
  exports of `@molstar/seqx-viewer` (spec model, ports, structure link, headless `createSeqViewer`; packages.md, Layers).
- **Gate**: the code mocks' examples compile against `@molstar/struct-plugin` (the `api/` types replaced by the
  package); the Node tests pass in quick and medium; a headless image of 1CBS captured (tiled equals untiled within one
  level a channel; canvas.md); the minimal composition draws, undoes and saves headless and every feature left out once
  still creates (composition.md, Consequences); **the author plays every mock on the real plugin**, with real data.
  Headless-only rows move to built (F-API, F-COMPOSE); rows with a UI part wait for slice-2.
- **Measurements** (plugin-context.md, Performance, unless named): startup ≤ 1.5× bare and ≤ 400 ms (medium; heavy
  bound); heap ≤ bare + 15 MB (heavy); scene derivation ≤ 1 ms at 10,000 cells (quick), scaling to 100,000 (heavy);
  checkpoint at 10,000 cells ≤ 50 ms, ≤ 20 MB (heavy); one model write per engine update (quick); the managers'
  subscription cost (Guardrail 3); session open of 2,000 cells and 20 steps ≤ 2 s in Node, save and translate at that
  size (heavy; session.md); the security bounds on the largest real sessions (security.md); keyword resolution on
  1,000,000 atoms under a frame, toggles independent of the selection's size, marks coalesced (selection.md); label
  providers under 0.1 ms (interaction.md); a pure preset's `build` on 1,000,000 atoms' facts ≤ 16 ms (heavy; 10,000
  quick; presets.md); facts of a 1,000,000-atom structure off the frame, Entities of a 2,000-chain structure under a
  frame (scene-model.md); `config.sequence.syncLimits.residues` (50,000) measured, the link's table built once per
  structure (formats.md); volume streaming's and the focus representation's settle counters; an 8K PNG of 4V6X within
  its bound, a tiled render at 8,192² (render target capped at 4,096) under `maxPixels`' estimate (heavy, native GL;
  canvas.md).
- **Depends on**: slice-0's gate (the API frozen, budgets, `run`, CORE-POLICY, QUERIES).

### slice-2: the default UI

The shell and every view as parallel lanes, each built from the Patterns and its mock, binding slice-1's models, and
deleting its mock at merge. Each lane owns the `@molstar/ui` rows its view first draws.

| Stage, wave | Lane | Builds ([views.md](../../design/views.md) unless named) | `@molstar/ui` rows it owns (packages.md) | Mock retired |
|---|---|---|---|---|
| A, 1 | SHELL | the shell (desktop and compact width), the stage and its chrome (toolbar's camera items, status column, glass mark, canvas ink, the busy overlay), bottom-row slots, tab hiding and the kept layout; `domPorts()`, `domCanvasHost`; the app with `compose.ts` and `?pdb=`; visual-language's lint rule (composition.md, The app; visual-language.md, Consequences) | the stage's bottom-row slots, a card's own width, a floating window's corner kept per pane, a focused view claims Escape | `Mocks/Shell` (but compact height) |
| A, 1 | FORMS | every params-form row: the editor registry, a row for a param no editor claims, "N changed" and `Expandable` `meta`, paging past two levels, a per-row changed mark and Use default, a select's choices with their own `when`, a disabled form or field with its reason, a styled number field with its unit | all params-form rows (one owner for `params-form.tsx`) | — |
| A, 1 | HOME | Home with its load actions and drop, the remote states well | the per-element drop target | `Mocks/Home` |
| B, 2 | SCENE | Scene with the tree and the inspector (the full form through the editor registry, the quick section) | — | `Mocks/Scene` |
| B, 2 | MENU | the command menu complete (sentence, completions, own forms, Options fold, groups, Open where it lives) | the second control, long explanation, `not-found` vs `invalid`, hint and `field`, group minimum and placement, `Choices` columns, a row's thumbnail and description | `Mocks/Commands` |
| B, 2 | SELECTION | the atom and canvas menus, the selection bar, the Selection panel (layers, show as, components, measure and label, focus, clipping, superposition, move), the measure tool | the context menu's title row and per-item picture | `Mocks/Selection` |
| B, 3 | LOOKS | presets' Preset and Styles groups with pictures, the theme picker as painted tiles, quick settings, palette and legend, wiggle, the canvas settings card, built-in legends in the overlay corners ([themes.md](../../design/themes.md), [presets.md](../../design/presets.md), [canvas.md](../../design/canvas.md)) | — | `Mocks/Presets` |
| B, 3 | HIST-LOG | the History panel, the Log, status tasks ([reporting.md](../../design/reporting.md)) | status tasks with parent and children, `LogEntry` fields, `HistoryView`'s go-to, a step's target, the large-scene notice | `Mocks/History` |
| B, 3 | SETTINGS | Settings and the Storage view, `browserStorage()` in the app, two tabs ([persistence.md](../../design/persistence.md)) | `SettingsView` meta and footer slots, the storage adapter | `Mocks/Settings` |
| B, 4 | HELP | Help, key remapping, canvas keys | several keys per command, bindings as a table, Help's keys by area and search | `Mocks/Help` |
| B, 4 | SNAPSHOTS | the snapshot list, the Story card, the unknown-hosts prompt, Save, Open, share link ([markdown.md](../../design/markdown.md), [session.md](../../design/session.md)) | Markdown link states, focus and tap, an image's height bound; `StepCard` slots | `Mocks/Snapshots` |
| B, 4 | EXPORT | the export card's Image output (the frame previewed and outlined, resolution, format, crop, download and copy, print size and legend, the camera section) | — | `Mocks/Export` (but Animation) |
| B, 5 | SEQ-BAND | the sequence band, the Sequence node and its inspector, tracks and colors; the trajectory row and canvas bar | `TimelineRow`'s actions slot | `Mocks/Sequence` |
| B, 5 | VOLUME | the Volume controls, the levels control, the transfer function | — | `Mocks/Volume` |
| B, 5 | PARTICLES | the F-PART-\* views: list rows, targets, frames on the canvas bar, the inspector's quick section and source form | — | `Mocks/Particles` |
| B, 6 | STATE-TREE | the state tree page and node selectors | — | `Mocks/StateTree` |
| B, 6 | PLACES | every place of extensions.md's list mounted in the viewer (scene row with `opens`, stage pane docked and floating, canvas overlay, tool mode, atom menu rows, Home import, export and selection sections, conditional tabs, toolbar items, prefixes, sequence tracks, editors, label lines), each with a stand-in extension | — | `Mocks/StagePane` |

- **Rows**: the UI part of every row slice-1 built; F-SHELL-1, 2, 4…9 (compact by width), 11…17; F-THEME-\*;
  F-URL-1; F-HOME-\*; F-A11Y-1, 2 for its views.
- **Gains**: `@molstar/ui`: every "slice" row of packages.md but the shell's compact height and Console's rows (owners
  above). Engine, core, Seq\*: nothing.
- **Gate**: the author plays the app (open 1CBS from Home in two steps, by URL, by drop; the core tasks "Color a chain",
  "Show a ligand's surroundings", "Measure a distance", "Hide the solvent", "Save and reopen", "Share what I see", "Make
  a figure" (image) played at their counts; [ux-principles.md](../../design/ux-principles.md), Core tasks); the
  interaction matrix's rows of its views, each cell named by a test (ux-principles.md, The interaction matrix); a
  preference survives a reload; dark UI leaves the canvas unchanged; `Struct*/Viewer/Viewer/Minimal` and `Custom UI` with
  twins; the mocks of built views deleted; the novice pass.
- **Measurements**: the inspector's full form in one frame, an edit re-rendering one field (medium; packages.md); a drop
  of ten files one step, the overlay allocating nothing per drag-over (formats.md); the hover path at 0 B with no
  listener, one object with one (perf tier, 1cbs, 200 moves; interaction.md); marking a chain of a 1,000,000-atom
  structure in a frame (heavy); 64 layers on 10 representations of 4V6X in a frame (heavy; themes.md); previews under
  `config.themes.preview.budgetMs`; the default look of 1CBS and 4V6X within `config.canvas.frameBudgetMs` (heavy;
  canvas.md); a camera transition of 60 frames at 0 B from the plugin; bundle minimal ≤ 120 kB, default ≤ 350 kB over
  the engine (medium; plugin-context.md).
- **Depends on**: slice-1's gate.

### slice-3: the extensions

Each extension gets `src/struct-plugin.ts` and `src/struct-viewer.tsx`, its mock first where it has none (played at the
lane's design gate), then its built view deleting it (extensions.md, Defaults); its fetches move onto the asset manager
in its own lane.

| Stage, wave | Lane | Builds | Rows |
|---|---|---|---|
| A, 1 | MA | Model Archive: confidence, the PAE pane | F-EXT-MA-\* |
| A, 1 | CMDL | the command language and the Console | F-EXT-CMDL-\* |
| — | **mid-slice gate** | the pattern agreed: `Extensions/Model Archive/Mock`, `Extensions/Command language/Mock` retired; the matrix row "a plot cell"; EC-220…229 named by tests (extensions.md, Consequences) | |
| A, 1 | ANIM-VIDEO (beside the pattern: it uses no place) | animations as providers on the clock port, the engine's clock for the animation loop and Canvas3D, the export card's Animation output, video export ([canvas.md](../../design/canvas.md)) | F-ANIM-\*, F-EXT-VIDEO-1 |
| B, 2 | EXPORTS | geometry and model export | F-EXT-GEO-1, F-EXT-MODEL-1 |
| B, 2 | ROWS | Anvil, assembly symmetry | F-EXT-ANVIL-1, F-EXT-SYMM-1 |
| B, 2 | THEMES | PDBe, RCSB, DNATCO, SB NCBR charges, bond orders | F-EXT-PDBE-1, RCSB-1, DNATCO-1, SBNCBR-1, BOND-1 |
| B, 3 | CANVAS-SET | backgrounds, debug helpers | F-EXT-BG-1, F-EXT-DEBUG-1 |
| B, 3 | IMPORTS | wwPDB chemical components, G3D, JSON-CIF, Zenodo; kinemage's conditional tab (lazy) | F-EXT-WWPDB-1, G3D-1, JSONCIF-1, ZENODO-1, KIN-1 |

- **Gains**: `@molstar/ui`: the `TextInput` key port, a completion listbox keeping the field's focus, a mono label and a
  marked part of a label (CMDL). Engine: a clock (ANIM-VIDEO; canvas.md, Consequences).
- **Gate**: every extension's mock retired; `Mocks/Export`'s Animation story retired; every place in use by at least one
  real extension; the core task "Make a figure" with an animation.
- **Measurements**: each lazy extension's chunk and the default composition's first load (composition.md,
  Configuration: "measured in the extension host's slice"); the default bundle with every eager extension ≤ slice-2's
  default budget plus each extension's stated growth.
- **Depends on**: slice-2's PLACES and SHELL lanes (the host's views), slice-1's EXT-HOST.

### slice-4: hosts and the close

| Wave | Lane | Builds | Rows |
|---|---|---|---|
| 1 | HOSTS | embedded; the compact height rule, side sheet and `sheet.height`; the collapsed toolbar and host button switches | F-SHELL-9 (height), 10 |
| 1 | ELEMENT | the custom element; several viewers on a page, live canvases bounded; parts mountable alone (composition.md, Several plugins, The custom element) | F-CANVAS-2, 3; F-API-6, 7, 9 |
| 1 | URL | every URL parameter ([formats.md](../../design/formats.md)) | F-URL-2, 3 |
| 2 | INTER-TUNNELS | interactions, tunnels, struct_conn connections | F-EXT-INTER-1, F-EXT-SBNCBR-2, F-EXT-WWPDB-2 |
| 2 | VOLSEG | volume and segmentation with mesh streaming | F-EXT-VOLSEG-1, F-EXT-MESH-1 |
| 2 | A11Y | the accessibility sweep over every view | F-A11Y-1…6 |
| 3 | MEASURE | every budget of plugin-context.md's table re-run on the default composition with every extension, at full size | — |
| 3 | NOVICE | the full novice pass (Cross-cutting) | — |

- **Gains**: `@molstar/ui`: the shell's compact height rule, side sheet, `sheet.height`.
- **Gate**: `Mocks/Shell`'s last stories retired (the last mock); the late extensions' mocks retired;
  `Struct*/Viewer/Viewer/Embedded`, `Two viewers`, `Headless image`; the app's smoke run in a browser (heavy;
  composition.md, Tests); the full novice pass.
- **Measurements**: every budget at full size; the core tasks timed (ux-principles.md, Core tasks); the volume and
  segmentation list of 3,000 segments renders and scrolls within a frame (medium; extensions.md).
- **Depends on**: slice-3.

## Cross-cutting

### Hot files

The orchestrator's in every slice (the method's rule: lockfile, manifests, shared configs, the changelog folder, the
work folder): `pnpm-lock.yaml`, every `package.json` (exports maps, the `"./<dir>/_test/*": null` entries), `biome.json`,
`scripts/workspace/inventory.json`, the root `tsconfig.json`, `storybook/packages.ts`, `storybook/.storybook/preview.ts`
(the order), `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, `packages/struct/AGENTS.md`, the root `AGENTS.md`,
`.scaffolds/struct/_checks/*.json`, the slice's work folder ([packages.md](../../design/packages.md), Consequences).

One owner per stage; with a wide wave, most shared files go to the orchestrator at merge:

| File | Owner |
|---|---|
| `packages/struct/plugin/src/engine/bridge.ts` | slice-1 A: ENGINE (plugin-context.md: "one lane owns it"); slice-1 B: the orchestrator, applying each lane's stream at merge (SEL, SEQ, SESS, VOL-PART); slice-3: ANIM-VIDEO |
| `packages/struct/plugin/src/spec.ts` (`DefaultStructPluginSpec`) and the typed command map | slice-1 A: CORE; after: the orchestrator, appending each lane's feature and commands at merge |
| `packages/struct/viewer/src/spec.ts` (`DefaultStructViewerSpec`: tabs, toolbar, sections) | slice-2 A: SHELL; after: the orchestrator at merge |
| `apps/struct-viewer/src/compose.ts` | slice-2 A: SHELL; after: the orchestrator (extensions' entries, lazy stubs) |
| `packages/struct/{plugin,viewer}/_spec/README.md` | the stage A lane that creates it writes the skeleton (CORE, SHELL); each lane writes only its own sections |
| `packages/ui/src/components/params/params-form.tsx` | slice-2: FORMS only (every params-form row in one lane) |
| `packages/ui/src/shell/`, `stage/` | slice-2: SHELL; slice-4: HOSTS |
| `packages/ui/src/commands/`, `status/`, `log/`, `history/`, `markdown/` | slice-2: MENU, HIST-LOG (status, log, history), SNAPSHOTS (markdown); slice-3: CMDL (the text input) |
| `packages/plugin/**`, `packages/graphics/**` | slice-0: SPIKE (throwaway branch, never merged); slice-1 A: ENGINE (attach, counters); slice-1 B: CANVAS (tiling); slice-3: ANIM-VIDEO (clock) |
| `packages/seq/viewer/**` | slice-1: SEQ only |
| `packages/struct/storybook/src/_stories/support/` | slice-1: MOCK-ADAPTER, then the orchestrator (the fake plugin's deletion) |
| `packages/extensions/{sb-ncbr,wwpdb}/` | slice-3: THEMES, IMPORTS; slice-4: INTER-TUNNELS (one slice each, never beside) |

### Testing lanes

Each lane runs its folders' quick lane in its loop; the orchestrator runs the medium lane on the merged tree after
every wave and the heavy lane alone at the gate (root `AGENTS.md`, Tests; loop.md, Gates).

| Slice | Quick | Medium | Heavy |
|---|---|---|---|
| slice-0 | `run`'s concurrency, the policy's moved tests | — | the spike's numbers (by hand, recorded) |
| slice-1 | each area in Node on small fixtures; one model write per update; scene derivation at 10,000 | 1CBS sessions over two cells; the mocks on the real plugin as story compositions; headless image (native GL) | scaling to 100,000 cells and 1,000,000 atoms; session open at 2,000 cells; 8K and tiled renders |
| slice-2 | views and twins under jsdom | story compositions, the inspector's frame, the bundle sizes; axe over every view | large-scene frames (4V6X); the hover perf tier |
| slice-3 | each extension's two entries | its stories; lazy chunks | the default composition's first load |
| slice-4 | URL parsing, element attributes | two viewers | the app's smoke run in Chrome; every budget at full size |

### The extensions' order

Model Archive and the command language first (slice-3, stage A, with a gate of their own): between them they use the
scene row with `opens`, the stage pane, the atom menu, a sequence track, a canvas overlay, a conditional tab, palette
prefixes and a file format, so every later extension follows a place already proven ([extensions.md](../../design/extensions.md),
Defaults: the places are played in those two mocks). Then the export extensions and the rest with a UI today (slice-3,
stage B), the ones with no UI today last (slice-4). Each extension gets its two entries in place of its entries for the
viewers being replaced.

### Mocks

| When | What |
|---|---|
| slice-1's gate | every mock in `_stories/mocks/` and `_stories/extensions/` runs on the real plugin; `support/fake-plugin.ts` deleted |
| slice-2, at each view lane's merge | `Mocks/Home`, `Scene`, `Commands`, `Selection`, `Presets`, `History`, `Settings`, `Help`, `Snapshots`, `Export` (Image), `Sequence`, `Volume`, `Particles`, `StateTree`, `StagePane`; `Mocks/Shell` but its compact height stories |
| slice-3 | `Extensions/Model Archive/Mock`, `Extensions/Command language/Mock` (mid-slice gate); `Mocks/Export`'s Animation; every other extension's mock, made and retired in its lane |
| slice-4 | `Mocks/Shell`'s last stories (the folder goes); the late extensions' mocks |

The Patterns pages stay: they are `@molstar/ui`'s look, not mocks ([storybook.md](../../design/storybook.md)).

### Changelog and breaking changes

- Each slice adds its entry files to `.v6/changelogs/`, one per section of the draft it touches (root `AGENTS.md`;
  `.v6/changelogs/AGENTS.md`): `struct-slice-<n>.md` (Struct\*), `ui-struct-slice-<n>.md` (`@molstar/ui`'s additions),
  and one per engine change (`plugin-attach-canvas.md` and `plugin-tiled-image.md` in slice-1, `plugin-clock.md` in
  slice-3). Written by the lanes in their reports, applied by the orchestrator. A fix that also applies to 5.x (found in
  the spike or an engine lane) also goes into `CHANGELOG.md`'s `[Unreleased]`.
- **`breaking-v6-changes.md` lines are due**: slice-0, if Seq\*'s policy exports move rather than re-export
  (CORE-POLICY), and `CommandManager`'s concurrency (several runs at once where one ran); slice-1, the engine's canvas
  attach and the image pass if their signatures change; slice-3, the animation loop's clock (plugin-context.md,
  Consequences: "an entry in breaking-v6-changes.md where it breaks"). The rxjs move is not on this road (below).

### The novice pass

Standing in every slice that draws (slice-2 to slice-4; manifest, Adaptations), and in slice-1 over the mocks on the
real plugin: after its last drawing lane, a light agent plays a person in a visible browser with a task script per new
view, in light and dark, desktop and phone, split by groups; the orchestrator reproduces each finding before placing it
([loop.md](../../../_method/loop.md), Gates). It counts as a lane against the limit. slice-4's pass is the full one: the
core tasks timed against ux-principles.md's counts, in both click modes, touch and keyboard-only on
`Struct*/Viewer/Viewer/Default` ([views.md](../../design/views.md), Open; [ux-principles.md](../../design/ux-principles.md),
Tensions: docked panels measured on a 1280 × 800 screen).

### Deferred and after

| Row or work | Trigger ([features.md](../../design/features.md) unless named) | Where it would go |
|---|---|---|
| F-REPR-12 size layers | the engine gains a size layer | a lane after slice-2, on slice-1's layers |
| F-CANVAS-10 several viewports of one scene | v6.x | a work of its own after slice-4 (graphics: two cameras, one set of GPU objects) |
| F-CANVAS-11 a scene per view | 7.0 | not in v6 |
| F-CMD-16 agent tools, F-HIST-6 session record | the author asks | after slice-1 (the command surface complete), on `packages/ai` |
| F-SESS-11 export as MolViewSpec | after loading MolViewSpec ([session.md](../../design/session.md)) | a lane after slice-1 |
| F-STORE-4 recents | a view reads them ([persistence.md](../../design/persistence.md)) | with that view |
| F-EXT-JSONCIF-2 ligand editor, F-EXT-VOLTOOLS-1 volume tools, F-EXT-ORB-1 orbitals | an application needs it; the author asks ([extensions.md](../../design/extensions.md), Deferred) | an extension work after slice-4; volume tools first designs a drawing place for all |
| The engine off rxjs | the viewer being replaced and its packages deleted ([events.md](../../design/events.md)) | a lane of its own after that removal, with the graphics hover path made allocation-free; the bridge file goes |
| The replacement list | each row's trigger ([plugin-context.md](../../design/plugin-context.md), Guardrail 5) | read at every slice's fold-back |

Dropped rows stay dropped: F-SHELL-3, F-COMPOSE-8.

## Open for the author

Each with a recommendation; "configurable when in doubt" applies to behavior, and every choice here is an order or a
split, so where a slice ships part of a behavior it uses the item the design already has, never a temporary flag (the
annotation offer stays behind `config.annotations.offer` until slice-3's extensions bring annotations; the state tree is
off the rail by `viewerSpec.stateTree.onRail` as designed).

1. **A walking skeleton inside slice-1** (shell, stage, Home's load, Scene's tree) so the app opens before slice-2.
   Recommended: no; the mocks on the real plugin are the visible check, and a skeleton is either thrown away or is
   slice-2's stage A pulled forward. If the author wants it: slice-2's SHELL and HOME run as slice-1's wave 5 (after
   CORE, SCENE, DATA), kept, not thrown away; slice-1 grows by two lanes, its gate adds "open 1CBS in the app".
2. **slice-3 beside slice-2** once the host's views exist (SHELL and PLACES merged). Recommended: yes, as a second open
   work folder, but it shortens the road only if the lane limit rises: at three lanes at once both slices share the
   same seats. Alternative: strictly in sequence.
3. **The lane limit**: slice-1 and slice-2 are about 18 and 17 lanes; at three at once that is six waves each, and
   their lanes are independent by construction, so a higher limit in their `loop.md` shortens them directly.
   Recommended: the author sets it per slice (four or five for slice-1's stage B and slice-2's stage B, where lanes
   touch disjoint folders).
4. **The API frozen at slice-0's gate**: a later change to the public API is a drift note and a re-plan line, never a
   lane's edit. Recommended: yes; the invented names (NAMES) asked once, there.
5. **packages.md's slice column** names the old vertical slices ("slice 1", "slice 2", "slice (Help)"). Recommended:
   rewrite it at slice-0's close to this plan's slices and lanes (the inline-HTML parser to **now**); this lane edits
   only slicing.md.
6. **Large lanes**: slice-1's VOL-PART (volumes and particles) and SEL, slice-2's SELECTION and SCENE may each split at
   the slice's own plan. Recommended: split where the lane's brief passes one design's core.

<!-- Re-plans, one dated line each, appended here. -->
