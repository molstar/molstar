# Gate 0: the decision sheet

**Answered** (the author, 2026-11-25): "ok, go as recommended and we amend as needed once this actually runs. when in
doubt, generally go with "configurable" route." Every item below is decided as recommended; where a recommendation picks
one of several reasonable options, the pick is the default of a configuration item (`config.<area>.<item>` or
`viewerSpec.<area>.<item>`), the others its values.

Gate 0 promotes the 24 drafts in [drafts/](drafts/README.md) into `design/`. Before that the author answers every
question below. **Answer with "as recommended, except G-n: …"**; an item under _Already answered_ needs no answer unless
it is wrong. The last three sections are an agent's work once the answers are in: the `@molstar/ui` table needs a yes or
no per row; gaps and drift are amended into the drafts before promotion. Review 1's A1 to A5 are decided and not
repeated ([reviews/README.md](reviews/README.md)). The author's words are in
[sources/author](../../sources/author/README.md) (cited by section); the mocks are stories under
`packages/struct/storybook/src/_stories/` (cited as `Mocks/<Name>`, `Extensions/<Name>`, `Patterns/<Name>`); a mock is a
reference, never the source of truth.

## Already answered

- **G-1** Where the stage pane opens (Smaller: its default side). In the rightmost panel's place or floating, never a
  third column: "these should either replace the rightmost panel or be floating" (Mocks, batch 1). Applied in views,
  extensions, F-SHELL-17; the canvas-width option (`viewerSpec.stagePane.minCanvasPx`) is gone with it.
- **G-2** Scene and Selection in one panel (Smaller). No: Selection is its own panel, the selection plus the actions on
  it: "just need to combine the "selections" with the actions on them" (Mocks, batch 1). Update:
  [views.md](drafts/views.md) Tensions (close "One panel at a time vs Scene and Selection together").
- **G-3** A tree in `@molstar/ui` (Q18, part). Yes, built (`components/tree`: folds as one block, one chevron, 12 a
  level): "i think we talked about adding a tree component to packages/ui?" (Batch 2, play). Update:
  [packages.md](drafts/packages.md) What `@molstar/ui` gains (the tree row: built; reorder stays `reorderRows`).
- **G-4** Toasts (Q18, the toast host). A finished action and every failure go to the status line, with actions: "should
  things like the "copy" notification be toasts actually?" (Batch 1 fixes, play); "also move errors to the notification
  area" (Batch 2, play). Built: `StatusModel.post` with actions, auto-dismiss with its countdown. Update:
  [packages.md](drafts/packages.md) (the toast-host row: covered by `StatusLine`); [views.md](drafts/views.md) Home
  Defaults ("a failure keeps the form with the error under it" → the status line, visual-language B9).
- **G-5** Home's shape. One list of every load action as wells, no Open or Save buttons, Clear only while loaded, no
  Recent, MolViewSpec and SeqViewSpec as formats, no "Nothing loaded" line: "why the separate "open" and "save" ...
  really? and clear only show when something is loaded?"; "drop Recent from Home"; "mol/seqviewspec should be registered
  for "open file""; "don't need the "nothing loaded"" (Batch 2, play). Update: [features.md](drafts/features.md)
  F-HOME-1 (the "Nothing loaded" line, Clear's inline confirm → Undo), F-HOME-3 ("Structure panel" → Scene), F-STORE-4
  ("reopened from Home"); [views.md](drafts/views.md) Export ("Home's head (Open, Save, Save as, the recent files)");
  [composition.md](drafts/composition.md) Closed slots (`home.recent`).
- **G-6** Where a family's button opens the command menu. Centred, a modal: "we should keep it in the center, at least
  for now" (Batch 1 fixes, play). Applied (ux-principles 3, commands).
- **G-7** The export card. Image | Animation on top, the frame previewed in the card with Auto-crop, Resolution, the
  camera as information: "the video/image toggle should be on top" (Mocks, batch 1); "missing auto-crop" (Visual
  language, review); "use Resolution instead of Size"; "the "camera" in export should actually be info about the camera,
  not setting it" (Batch 1 fixes, play). Update: [features.md](drafts/features.md) F-EXPORT-2 ("replaces a small
  preview" → the preview in the card, the outline on the canvas), F-EXPORT-3 ("Image size" → Resolution), F-EXPORT-5
  (the box dragged on the preview, not the canvas).
- **G-8** The snapshot list and editor. Drag to reorder, the picture optional, actions on hover, Retake, compact and
  expanded views, the description full width; a renamed key renames its links ("hmmm ... ok"); the editor's preview runs
  no link ("no"); the Story card's header is the step's title ("yes title in header") (Batch 2, play). Update:
  [features.md](drafts/features.md) F-SNAP-1 ("thumbnails" → optional, two views), F-SNAP-4 (the header).
- **G-9** Volumes. Each volume and each representation a scene node, the full params, a quick uniform color, a slice's
  axis and position, direct volume's coloring: "different volume should just be different nodes in the scene tree"; "i
  am again missing the full params"; "should have quick way to change the uniform color"; "volume slice should get
  controls to select the axis and a slider for the axis position"; "missing the coloring options" (Batch 2, play).
  Applied in views (Volume controls); see G-105 and G-106 for what is left.
- **G-10** The sequence band's controls. In the Sequence node's inspector in Scene; the band shows the complex, no head:
  "perhaps should have the sequence section in scene instead for these controls to keep the view as clean as possible?"
  (Batch 2, play). Update: [features.md](drafts/features.md) F-SEQ-3 (style, letters, follow, legend in the inspector,
  not the node's menu).
- **G-11** The state tree's rows. 12 px a level, no transformer id on a row: "still too big offset in the state tree per
  level"; "likely don't need the raw id of the transform in the tree?" (Batch 2, play). Update:
  [views.md](drafts/views.md) State tree; [features.md](drafts/features.md) F-TREE-1.
- **G-12** Actions on hover, states always; scrollbars in the side gutter; a state never moves a control: "controls
  should appear only on hover, except when they indicate state"; "position the panels so that the scrollbars appear in
  the "empty space""; "moving the ui on the switch ... yuck" (Batch 1 fixes and Batch 2, play). Applied (visual-language
  B6, B9); update: [visual-language.md](drafts/visual-language.md) B7 (the scrollbar rule is only in the patterns'
  checklist).
- **G-13** The inspector: often-used controls first, the full form below, no Detail strip; a Uniform swatch opens the
  picker in place: "custom often used controls up, detailed below"; "the "uniform" color should likely get a color
  picker popup" (Batch 2, play). Applied (visual-language B3; `ColorTile` built).
- **G-14** Scene's toolbar: Preset and Styles visible (opening the command menu), Component options behind a gear;
  extension rows lead to their views: "scene should have presets and styles visible"; "things like the PAE etc will need
  a way to navigate to them" (Batch 1 fixes, play). Applied (views Scene, extensions Defaults: Open on the row).
- **G-15** The PAE pane: the diagonal, a box to move, resize and clear, `panel-right` on whatever opens it: "the pae UI
  should show the diagonal, X button (maybe?) to close and have ability to resize the box"; "maybe the one on the
  right?" (Batch 2, play). Update: [extensions.md](drafts/extensions.md) Model Archive, UI (diagonal, move and resize,
  two tones for the aligned and scored ranges, axes, the opener's icon).
- **G-16** The selection bar's Color opens the Selection panel at its section, the one exception to the command-menu
  rule: "one (or few) exception to the rule of bringing up the command menu" (Batch 2, play). Applied (views,
  ux-principles 3); Show as is G-79.
- **G-17** Mocks: a reference, not the source of truth; every mock in a `Docked` place on the right; mocks are not split
  for size; component patterns first ("we don't need to split mocks"; "make all mocks use Docked"; "do you think we
  should add "component mocks""; Batch 1 fixes and Batch 2, play). Update: [storybook.md](drafts/storybook.md) The tree
  (Design › Visual language and Patterns pages; the mock list as built; `Docked`).

## To decide

### Shape-setting

- **G-18** One command definition per operation, no operation layer; `plugin.api` generated, typed results. **Rec: yes**
  (commands Q1): one place for params, effect, undo and keys. Changes: commands, composition.
- **G-19** Two click modes (Interact: a click focuses, modifiers select; Select) or one (a click selects, a double click
  focuses). **Rec: two**, the mode always on the canvas (ux-principles Tensions): a stray click never changes the
  selection. Changes: ux-principles, interaction, selection, events.
- **G-20** One serializable `Target` everywhere; `Loci` only from a `loci` entry and inside the hover path. **Rec: yes**
  (selection Q1, interaction Q1, events Q3): one shape for commands, events, sessions and hosts.
- **G-21** A component is a target (keyword, address, query), a bundle only past the address limit. **Rec: yes**
  (scene-model Q1): it survives a structure switch.
- **G-22** Named selections are committed and replace groups; focus transient with "Keep this view". **Rec: yes**
  (selection Q2, Q3): what is saved is what the person named.
- **G-23** Events and states by one rule (an event per interaction, a state where it has a current value), observe-only,
  behavior through `config.bindings`, synchronous after the plugin's reaction. **Rec: yes** (events Q1, Q2, Q5).
- **G-24** Every read carries an origin, judged by a policy-checking asset manager (A3: it wraps `resolve`). **Rec:
  yes** (security Q1).
- **G-25** The canvas's look is the session's (saved, undone), its device settings preferences. **Rec: yes** (canvas
  Q1).
- **G-26** Style layers as plugin-owned `struct:layer` nodes over targets, compiled into the engine's cells. **Rec:
  yes** (themes Q2).
- **G-27** A preset is pure data out, applied as one transaction; engine presets wrapped until ported. **Rec: yes**
  (presets Q1).
- **G-28** One label-line registry, shared with Seq\*'s hover card. **Rec: yes** (interaction Q3).
- **G-29** A failure carries a result class (control flow) and a specific `struct.*` code. **Rec: yes** (reporting Q2).
- **G-30** The library keeps nothing by default; the app opts into IndexedDB (a `localStorage` mirror for the first
  paint). **Rec: yes** (persistence Q1, Q2).
- **G-31** The undo table: commits and session open or clear undone; camera, live selection, focus and the snapshot
  list's edits not, each with its own short history. **Rec: yes** (plugin-context Q5, commands Q6).
- **G-32** Shift+click extends (a plain add with no earlier pick: `Mocks/Selection`), Cmd/Ctrl+click toggles, on every
  surface, in both modes. **Rec: yes** (ours): one grammar on every surface.

### Public API and engine changes

- **G-33** The params form: it already draws every `ParamDefinition` type, nested (`params-form.tsx`); left to add: one
  **editor registry** (by type, format, provider) read by every form, and the form rows of the `@molstar/ui` additions
  table. **Rec: yes, slice 1** (commands Q3, packages Q1): the inspector needs it. Changes: packages (the row's "flat
  fields only" is stale), commands.
- **G-34** `CommandManager.run(id, args, { signal, dryRun })`, concurrency derived from the effect (a `view` or `read`
  run beside a commit, commits queued), not from each command's `when` (`Mocks/Commands`); `dryRun` serves the export
  card's check (`Mocks/Export`) instead of an `export.plan`. **Rec: yes, slice 1** (A3; packages Q1). Changes: commands,
  packages, plugin-context.
- **G-35** The other `@molstar/ui` additions: the `@molstar/ui` additions table, a yes or no per row. **Rec: as the
  table says.**
- **G-36** Engine changes: attaching a canvas after a load, a clock for the animation loop, tiled export, settle
  counters. **Rec: yes, each a lane of the slice that needs it** (plugin-context Q6, canvas Q3, Q4).
- **G-37** Seq\*'s asset policy and archive limits promoted to `@molstar/core`. **Rec: yes** (security Q3): one policy
  for both modules.
- **G-38** The plugin imports seqx-viewer's headless modules (the spec model, the ports, `StructureSide`). **Rec:
  through subpath exports now** (packages Q6 says "by path": the root rule forbids reaching into `src`), moved into
  seqx-core with Seq\*'s next slice. Changes: packages, formats.
- **G-39** `repr` additions (a language built at run time, ids unique across a level). **Rec: yes if slice 1's schema
  needs them** (packages Q5).
- **G-40** Seq\*'s `queries` principles module moved into the shared package. **Rec: yes** (selection Q5).
- **G-41** Parts of the default UI mountable alone (`mountSceneTree`, `mountInspector`, `mountThemePicker`, …). **Rec:
  yes** (ours): a custom UI reuses the hard parts. Changes: views.

### Scope

- **G-42** Extensions in the first version: all planned; those with no UI today in a late slice; volume tools, orbitals,
  the ligand editor deferred. **Rec: yes** (extensions Q1, Q3).
- **G-43** v5 sessions: translate the data tree, assets, camera, scene, snapshots with transitions, selections as late
  queries; drop focus, behaviors beyond settings, unknown extension ids, each with an issue. **Rec: yes** (session Q5).
- **G-44** Export as MolViewSpec later; loading first. **Rec: later** (session Q6).
- **G-45** The kept record of runs (F-HIST-6). **Rec: defer** (ours), with the agent tools: no view of v1 reads it.
- **G-46** The share link (F-SESS-10) as an entry and a view. **Rec: yes** (features).
- **G-47** Size layers until the engine has one (F-REPR-12). **Rec: deferred** (themes).

### Smaller

Each **as its draft recommends** unless noted.

- **G-48** Session files `.molsj` (tree) and `.molsx` (archive) (session Q4, formats Q1): a v5 build never misreads one.
- **G-49** Cell state in the `cell:` namespace; snapshots as steps (session Q2, Q3).
- **G-50** History bounded by `config.history.limit` 10 and `maxCheckpointBytes`, numbers from slice 0;
  `settle(options)` with a 30 s default timeout (plugin-context Q3, Q4).
- **G-51** An extension reaches the engine only by `StructExtension.engine` and `engineHook` (plugin-context Q2).
- **G-52** Non-flat params in the command menu's Options fold, a card only for the few long ones (commands Q2).
- **G-53** Ids: areas as nouns, `data.load-*`, extensions by their id (commands Q4).
- **G-54** Two specs, two entries per extension in its own package; one shape for features and extensions; closed slots;
  `core` never removable; `<struct-viewer>` (composition Q1 to Q5, packages Q3).
- **G-55** The plugin imports `@molstar/ui`'s headless models; the app is `@molstar/struct-viewer-app` (packages Q2,
  Q4).
- **G-56** The five lazy extensions in the app, measured in the extension host's slice (extensions Q4).
- **G-57** The Storybook: `Struct*` group, extensions' stories in the storybook package, online stories marked and out
  of the smoke run, Seq\* after Struct\* (storybook Q1 to Q4, extensions Q2).
- **G-58** The Seq\* structure adapter inside the `sequence` feature until a second host asks (formats Q2).
- **G-59** Several MolViewSpec files dropped: merged, snapshots appended; `splash=off` the only splash value (formats
  Q3, Q4).
- **G-60** Auto-frame on the first load only; the chosen animation saved in the session's `view` level (canvas Q2, Q5).
- **G-61** The palette in the `scene` level, `standard` by default; the background never follows the UI theme (themes
  Q1, Q5).
- **G-62** "Applies to some" listed and marked; a theme that applies to none absent; the registry answers per structure,
  so a form needs a per-choice `when` (themes Q3; `Mocks/Commands`, `Mocks/Scene`, `Extensions/Model Archive`).
- **G-63** Theme previews computed headless, sampled, cached per structure (themes Q4; who paints N tiles:
  `Mocks/Commands`).
- **G-64** Granularity per gesture, the toolbar setting hover and select together; touch hover by a 400 ms hold
  (interaction Q2, Q4).
- **G-65** Click slop 4 px (10 on touch); selection history 10, camera history 20 (ux-principles Defaults).
- **G-66** PyMOL the default query language in the default composition, MolScript in a minimal one; author numbering
  (selection Q4, Configuration).
- **G-67** Measurements by bundle and structure hash, re-mapped by atom identity (selection Q6).
- **G-68** A switch updates the structure in place; visibility committed and undoable (coalesced per gesture);
  properties on demand only (scene-model Q2 to Q4).
- **G-69** Presets: `keep-mine` by default, preview on hover, saved presets in v1, a one-structure MolViewSpec as a
  preset later (presets Q2 to Q5).
- **G-70** Markdown: the engine's dialect only; every link through the link table, never `tryExecute`;
  `snapshot.play-transition`; the engine's query action fixed in its own change; audio in the plugin (markdown Q1 to
  Q5).
- **G-71** Every run takes an `AbortSignal`; one log, issues and toasts its views; English only (reporting Q1, Q3, Q4).
- **G-72** The app reads any public host without credentials, private networks refused from untrusted origins; the
  `safe` flag only narrowed by configuration; the default bounds (256 MB tree, depth 512, 2,000,000 nodes, 1 GB archive)
  measured in slice 1 (security Q2, Q4, Q5).
- **G-73** Sessions kept in the browser in v1; last write wins between tabs (persistence Q3, Q5).
- **G-74** Recents (persistence Q4). Home shows none (G-5). **Rec (ours): defer F-STORE-4** and the `recents` store
  until a view reads them; the command menu's Recent is the manager's own.

### Raised by the mocks

Shell and stage pane:

- **G-75** Rail presses: the shell's view state, or `view.open` for every caller? **Rec (ours): `view.*` commands for
  every caller** (rail, Back, Pop out, Dock), `view` effect, never a step: one grammar (ux-principles 3), a host's own
  rail does the same. `Mocks/Shell`, `Mocks/StagePane`.
- **G-76** With nothing loaded, Scene, Selection and Snapshots stay on the rail with their empty states. **Rec: stay**
  (a stable rail). `Mocks/Shell`.
- **G-77** Embedded only as the host's option, not by size. **Rec: option only**; size gives compact. `Mocks/Shell`.
- **G-78** A pane with one plot: its title only, the tab strip from two (`Segmented` in the body). **Rec: yes**; closing
  a pane clears its marks, switching tabs keeps them, for every pane; a floating pane stays on top until closed; at
  phone width a sheet over the canvas, the structure visible above. `Mocks/StagePane`, `Extensions/Model Archive`.
- **G-79** The selection bar's Show as: the command menu at its group ("Yes, command menu", Batch 1 fixes) or the
  Selection section (views.md now)? **Rec: the command menu**; Color alone is the exception (G-16). Changes: views Stage
  chrome, ux-principles 3.
- **G-80** A click on a plot cell: selects the pair (an act, Restore after), a drag only marks. **Rec: yes**; amend
  EC-226 to "never by hover or drag". `Mocks/StagePane`.
- **G-81** A plot's crosshair: **Rec: `hover.set`** (as the sequence band), a box `highlight.mark` owned by the plot
  with a `tone` param (one owner, two tones), `preview` kept for command previews. `Mocks/StagePane`,
  `Extensions/Model Archive`. Changes: interaction, commands.
- **G-82** After a failed fetch the pane's offer stays as before; the failure is in the status line (B9). **Rec: yes.**
  `Mocks/StagePane`, `Extensions/Model Archive`.

Selection:

- **G-83** Color on the selection: `representation.color` or `representation.add-layer { kind }`? **Rec:
  `representation.color` as the sentence, compiled into a color layer** (the layers model is the truth); the bar and the
  section run the same. Changes: commands, views, themes. `Mocks/Selection`.
- **G-84** A second color on the same atoms: **Rec: replaces the layer of the same place and kind**; other kinds stack.
  `Mocks/Selection`.
- **G-85** The summary menu's Make a component, Measure, Clip…: **Rec: open their sections** (they need input; "…" on
  the label). `Mocks/Selection`.
- **G-86** A double-click runs two clicks before `focus.set`: **Rec: no wait**; the repeat writes one history entry.
  `Mocks/Selection`.
- **G-87** Named selections offered in the summary menu, the target field's completions and the Select group. **Rec: all
  three**; saving under an existing name replaces it (a commit, undoable). `Mocks/Selection`.
- **G-88** Below the compact width the select button's menu folds into Tools. **Rec: yes.** `Mocks/Selection`.
- **G-89** Measure from the selection: **Rec: atoms in the order added (F-SEL-12) only**; a range says "A distance needs
  2 atoms"; the Measure tool for picking. `Mocks/Selection`.
- **G-90** The Select-mode hint is a line only (⌘K in it). **Rec: yes.** `Mocks/Selection`.

Commands menu:

- **G-91** A group only for three or more commands. **Rec: yes.** `Mocks/Commands`.
- **G-92** The category caption is the area's title ("Representation"). **Rec: yes.** `Mocks/Commands`.
- **G-93** A target resolving in two structures: **Rec: the completion offers one row per structure**; at run time it
  fails with a hint naming them. `Mocks/Commands`.

Export:

- **G-94** Cancel: **Rec: the task's Cancel aborts the run's signal** (the status column's, a view's own); no `*.cancel`
  commands; a host aborts its own call. Same for History's task pill. `Mocks/Export`, `Mocks/History`.
- **G-95** The size bound: canvas.md's 12,000 × 8,000, views and F-EXPORT-3's 8,192 a side, `maxPixels` 8,192². **Rec:
  one bound, `config.export.image.maxPixels`, tiled past the device's limit**, set in the export slice; 8,192 is the
  device's, not a bound. Changes: canvas, views, features.
- **G-96** Switching mm and in converts the number; the crop kept as fractions on a size change; Download with Auto-crop
  waits for the settle, bounded (`viewerSpec.export.frame.maxWaitMs`); a drag on the preview from None starts a box.
  **Rec: yes.** `Mocks/Export`, [mocks-batch-1-gaps.md](mocks-batch-1-gaps.md).

History and Log:

- **G-97** History's order: newest first, undone struck through (views, F-HIST-3) or `HistoryView`'s (oldest first, the
  position at the foot, undone muted after it)? **Rec: `HistoryView`'s**; amend views and F-HIST-3. `Mocks/History`.
- **G-98** The Log a view of its own, opened from History's header and the status line. **Rec: yes.** `Mocks/History`.
- **G-99** Undo says "Undid Hide the water · Redo" in the status line; a failed task's toast has Show (the Log); a
  cancelled run says "Cancelled …" unlogged; a repeated warning is one entry with a count, the plugin's. **Rec: yes.**
  `Mocks/History`.

State tree:

- **G-100** Retry of a failed cell: **Rec: `state.update { ref, force: true }`, not a step**; a failed Update is
  refused, the cell keeps its values (amend F-HIST-1: a failed load leaves a failed cell). `Mocks/StateTree`.
- **G-101** The page: folds follow `cell:collapsed`; search is a plain filter (label, transformer, ref); opens at the
  Scene's picked node's cell; edits as a draft with Update (one step); a count of failed cells in the toolbar. **Rec:
  yes.** `Mocks/StateTree`.

Sequence and trajectory:

- **G-102** The band: a pane of the split stage (resizable, never over the structure), not an overlay slot; a complex
  one block a chain, named by its chain (the entity in the tooltip). **Rec: yes**; amend F-SEQ-1 ("over the canvas
  top"). `Mocks/Sequence`.
- **G-103** The Sequence node: one `sequence.set-chains { structure, chains, apart }` behind a chain checklist and a
  search by chain id (plus the canvas pick) for 1,000+ chains; facts "3 tracks · auto"; the eye shows or hides the band;
  follow and legend in the inspector; "N hidden" counts tracks turned off; past the gate a muted "whole chains" line;
  the toolbar's Sequence item opens the command menu at its group. **Rec: yes.** `Mocks/Sequence`.
- **G-104** The trajectory bar at the stage's bottom row, "Model 3 of 10" on the row too; an ensemble's band hover
  lights the shown model only; hierarchy presets (all models, unit cell, …) are the structure menu's rows, not the
  Preset menu. **Rec: yes.** `Mocks/Sequence`, `Mocks/Presets`.

Volume:

- **G-105** A volume representation gets the quick section (a Show as strip with icons, Color swatches, Opacity) over
  its level and form ("should the "display as" get similar icons", Batch 2, play, asked); no name of its own; the focus
  kept on Type across a type change (EC-38); the volume's other levels as quiet markers on the histogram. **Rec: yes.**
  `Mocks/Volume`. Changes: views, F-VOL-3.
- **G-106** Direct volume: the transfer function's colors color it once set (Volume Value until then); its points inline
  in the session; streaming: the Density row's eye is `volume.set-streaming`, a changed request keeps the old density
  until the new arrives. **Rec: yes.** `Mocks/Volume`.

Presets, Scene, Settings:

- **G-107** A preset with params applies at its defaults, its form in the inspector (Apply again); the menu's captions
  are the presets' groups; one mode for every row; the browse delay is the manager's; a saved look's description lists
  what it keeps as written; saved presets' Remove and Export in Settings › Storage. **Rec: yes.** `Mocks/Presets`.
- **G-108** A params fold nests two levels inline, deeper pages (EC-251); "Show all" stays open after a search. **Rec:
  yes.** `Mocks/Scene`.
- **G-109** Settings: `settings.set` areas are the page's groups; only Forget everything asks; forgetting Settings
  resets the running values; representation quality is the scene's look (Component options), the device's lever Pixel
  scale. **Rec: yes.** `Mocks/Settings`.
- **G-110** Each area's items and each effect's params (occlusion, shadow, outline, depth of field, bloom, fog, light
  direction, background styles, marking colors): **Rec: canvas.md lists them** from the engine's params, before the
  Settings slice. `Mocks/Settings`.

Snapshots, Help, Home:

- **G-111** Add's include set a standing choice beside Add (default data, scene, camera); the list's view kept in the
  viewer's `layout` store; one restore time for every Restore (`viewerSpec.restoreMs`, 8 s); Clear only in the command
  menu; a `#key` to no snapshot inert and muted; a blocked link's reason in its tooltip. **Rec: yes.**
  `Mocks/Snapshots`.
- **G-112** Help: a search over keys and Basics (titles, aliases, keys); a conflict names the command that runs; a remap
  is `settings.set` and the keymap follows; the engine's camera bindings read from the engine. **Rec: yes.**
  `Mocks/Help`.
- **G-113** A copy of an entry already loaded is offered by the result's status line ("Load a copy"). **Rec: yes.**
  `Mocks/Home`.

Extensions:

- **G-114** Model Archive: the picker lists structures that have or can fetch a PAE; a fetch the policy refuses disables
  Open with the reason; the box offers Select beside its clear; keys for the plot (a cell cursor, Shift+arrows a box) in
  its slice; confidence keeps its fixed bands (cut-offs later); no PAE color theme. **Rec: yes**; amend extensions Model
  Archive ("the PAE and confidence themes: their quick views and cut-offs"). `Extensions/Model Archive`.
- **G-115** Console: the tab's own label as its tooltip; a one-line empty state with examples; error lines wrap; no
  toast for a console run (the transcript says it), none of the menu's runs in the transcript; Enter on an error keeps
  the line; compact shows the composer and the last entry; dialect, Clear and Import are view state; a dropped script's
  files as chips in the composer; a script from Open files opens the Console. **Rec: yes.**
  `Extensions/Command language`.

Answered since by a later change, dropped: the chevron and the kind icon (the tree's one slot), facts on one line (B6),
the bar's trays (Color opens Selection), `representation.hide` vs `set-visibility` (both in commands.md), Shift+click's
command (`selection.extend`), extension rows in menus (the atom menu place), the Uniform tile (G-13), slider tracks at
narrow width (the narrow form), the export camera (G-7), Home's inline errors (G-4), `minCanvasPx` (G-1).

## `@molstar/ui` additions

"Built" was checked in `packages/ui/src`. Recommendation: **now** (before slice 1), **slice** (with the slice that first
draws it), **no**.

| Addition                                                                                                                      | Who needs it                                           | State                         | Rec                                            |
| ----------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------ | ----------------------------- | ---------------------------------------------- |
| `CommandManager.run(id, args, { signal, dryRun })`, concurrency by effect                                                     | commands, packages; `Mocks/Commands`, `Export`, `Home` | not built (one run in flight) | now                                            |
| params form: every `ParamDefinition` type, nested                                                                             | packages, commands                                     | built                         | —                                              |
| params form: an editor registry (type, format, provider)                                                                      | commands, packages, extensions                         | not built                     | slice 1                                        |
| params form: a row for a param no editor claims ("Edit in …")                                                                 | packages (EC-248); `Mocks/Scene`, `StateTree`          | not built                     | slice 1                                        |
| params form: "N changed" and `Expandable` `meta`                                                                              | visual-language B3; `Mocks/Settings`, `Selection`      | not built                     | slice 2                                        |
| params form: a per-row changed mark and Use default                                                                           | F-LOOK-2; `Mocks/Settings`, `Scene`                    | not built                     | slice                                          |
| params form: a field error (`aria-invalid`, a line under the field)                                                           | visual-language B9; `Mocks/Home`                       | not built                     | now                                            |
| params form: disabled, a whole form or a field with its reason                                                                | `Mocks/StateTree`, `Export`                            | not built                     | slice                                          |
| params form: paging past two levels                                                                                           | EC-251; `Mocks/Scene`                                  | not built                     | slice 2                                        |
| `Tree` (folds, one chevron, keys, virtual)                                                                                    | views; author (G-3)                                    | built                         | —                                              |
| `ViewRow` `size`, `content`, `plain`, actions on hover, `rowState`, row states                                                | visual-language B6                                     | built                         | —                                              |
| `ColorTile`, a Uniform swatch opening the picker                                                                              | author (G-13); `Mocks/Volume`, `Selection`             | built                         | —                                              |
| `Swatches`, `Caption`, `Segmented` `lg`, units, toolbar badge, view kind, `Expandable` footer, `.msui-block`, the narrow form | visual-language Proposed additions                     | built                         | —                                              |
| `ViewToolbar` with a growing multi-line field                                                                                 | `Extensions/Command language`                          | built                         | —                                              |
| status actions and auto-dismiss with countdown (the toast host)                                                               | packages; author (G-4)                                 | built                         | —                                              |
| a checklist row (`ViewRow` `role="checkbox"`)                                                                                 | `Mocks/Sequence`                                       | built                         | —                                              |
| status tasks with parent and children                                                                                         | reporting; `Mocks/History`                             | not built (flat tasks)        | slice 2                                        |
| `LogEntry` `code`, `context`, `action`, `count`                                                                               | reporting; `Mocks/History`                             | not built                     | slice 2                                        |
| `HistoryView`: go to a step by command, a step's target, the large-scene notice                                               | `Mocks/History`                                        | not built                     | slice 2                                        |
| `dom/drop-target` per element                                                                                                 | packages; `Mocks/Home`                                 | not built                     | slice (Home)                                   |
| storage adapter (IndexedDB, a `localStorage` mirror)                                                                          | persistence                                            | not built                     | slice (app)                                    |
| shell: a card's own width                                                                                                     | views (export 640); `Mocks/Shell`, `StagePane`         | not built (column width)      | slice (export)                                 |
| shell: Back in a card's title bar                                                                                             | views, extensions; `Mocks/Shell`, `StagePane`          | not built                     | now (or Back is close)                         |
| shell: a compact height rule, a side sheet, `sheet.height`                                                                    | views, F-SHELL-9, EC-353; `Mocks/Shell`                | not built                     | slice (shell)                                  |
| shell: a focused view claims Escape before the card closes                                                                    | `Mocks/StagePane`                                      | not built                     | slice                                          |
| shell: a reactive view title (a snapshot's name, a summary)                                                                   | `Mocks/Snapshots`, `Selection`                         | not built                     | now                                            |
| shell: a floating window's corner placement, kept per pane                                                                    | `Mocks/Shell`, `StagePane`                             | not built                     | slice                                          |
| stage: bottom-row slots shared by the selection and trajectory bars                                                           | `Mocks/Shell`                                          | not built                     | slice (stage)                                  |
| command menu: a row's thumbnail and description                                                                               | presets, views; `Mocks/Presets`                        | not built                     | slice (presets)                                |
| command menu: a second control in a format, a long explanation, `not-found` vs `invalid`, a failed run's hint and `field`     | commands; `Mocks/Commands`                             | not built                     | slice 2                                        |
| context menu: a title row; per-item picture and description                                                                   | ux-principles (atom menu); `Mocks/Selection`, `Scene`  | not built                     | slice 2                                        |
| `Choices` columns by width                                                                                                    | `Mocks/Commands`                                       | not built (fixed or auto)     | slice                                          |
| `ActionFooter`: a disabled reason, a tooltip, no apply action                                                                 | `Mocks/Selection`, `Home`, `Settings`                  | not built                     | now                                            |
| `SettingsView` meta and footer slots                                                                                          | `Mocks/Settings`                                       | not built                     | slice (settings)                               |
| Markdown: link states (inert, as text), focus and tap, image height bound                                                     | markdown; `Mocks/Snapshots`                            | not built                     | slice (snapshots)                              |
| `StepCard` slots (transition scrubber, audio bar)                                                                             | views; `Mocks/Snapshots`                               | not built                     | slice (snapshots)                              |
| `TimelineRow` actions slot                                                                                                    | `Mocks/Sequence`                                       | not built                     | slice (trajectory)                             |
| a styled number field with its unit outside the form                                                                          | `Mocks/Volume`                                         | not built                     | slice                                          |
| several keys per command; bindings as a table by mode; Help's keys by area and scope, search                                  | commands Keys; `Mocks/Help`                            | not built                     | slice (Help)                                   |
| `TextInput` key port; a completion listbox that keeps the field's focus; a mono label, a marked part of a label               | `Extensions/Command language`                          | not built                     | slice (Console)                                |
| a plot's axes and a ticked scale                                                                                              | `Extensions/Model Archive`                             | not built                     | no: in the extension until a second plot       |
| a view head slot above the scroll                                                                                             | `Mocks/Help`                                           | not built                     | no: `ViewToolbar` in a fill view               |
| grouped list                                                                                                                  | packages                                               | not built                     | no: no mock needed it (rows and `reorderRows`) |
| tabs, preview card, the stage's crop box, `StagePlaceholder` export                                                           | packages; `Mocks/Shell`                                | not built                     | no                                             |

## Gaps in the drafts

Commands missing from [commands.md](drafts/commands.md)'s table (argument shapes with them):

- stage pane: open, show, close, pop out, dock (or `view.*` by G-75); `view.show-section` (views uses it).
- `selection.restore { index }` (views, selection name it).
- `snapshot.set-key`, `snapshot.set-duration` (the editor's fields); the list's delay and a step's return to it.
- `history.go { step }` (Undo to, Redo to).
- `volume.add-representation`; every `volume.*` argument shape; `volume.set-streaming { retry }`.
- `sequence.set-chains` (G-103), the legend and follow settings.
- `trajectory.set-options { mode }` (mode outside `play`).
- the hierarchy presets' ids (`all-models`, unit cell, …) ([presets.md](drafts/presets.md)).
- extensions' own: `pae.show`, `pae.set-strips` ([extensions.md](drafts/extensions.md)); the Console's (view state,
  G-115).
- `highlight.set`, `.mark`, `.clear` argument shapes (`{ channel, target }`, `{ owner, target, tone }`).
- `representation.update` and `state.update` carry the changed path and a coalesce key (a slider is one step).
- a long run's progress and its link to its task (tiles, frames, a fetch) ([reporting.md](drafts/reporting.md)).
- a command with two keys (the menu's mod+K and shift+mod+P, `camera.back`'s B and alt+←) (Keys).

Models missing from [plugin-context.md](drafts/plugin-context.md)'s table:

- `models.selection`: mode, last picked (the Shift+click start), `named` ([selection.md](drafts/selection.md)
  `SelectionModel`).
- `models.scene`: a group's pending state, a row's fetch state; `SceneNode.label` stored plain, the suffix display only
  ([scene-model.md](drafts/scene-model.md)).
- an export model: settings, preview state (settled, stale), the queue and its progress ([canvas.md](drafts/canvas.md)).
- `models.presets` (catalog, saved, applied) and a preset's icon or thumbnail field ([presets.md](drafts/presets.md)).
- `models.volumes` with each map's statistics and histogram.
- the session summary (F-HOME-1), `models.formats`, the load-action registry ([formats.md](drafts/formats.md)).
- a read-only cells model for the state tree.
- `models.snapshots`: the current step, the last removal, playing; `models.audio`'s shape
  ([markdown.md](drafts/markdown.md)).
- a history step's target and change (F-HIST-3).
- where a stage pane's place and floating box are kept (the viewer's `layout` store)
  ([persistence.md](drafts/persistence.md)).

Place contracts in [extensions.md](drafts/extensions.md), The places:

- Conditional rail tab: an always-shown tab (no constant `when`).
- Scene row: `opens` may be an async command (fetch, then open), the row busy until it settles.
- Stage pane: its context (which structure it is about).
- Atom menu: a heading row with the target's label.
- Export output: the encoder's constraints (an even size and no alpha for MP4, a frame cap for GIF).

Values and states not drafted:

- the crop's minimum (32 px a side), which edges keys resize, the tile count before a render
  ([canvas.md](drafts/canvas.md)).
- streamed density: the EM channel, the 2Fo-Fc and Fo-Fc defaults, radius and detail ranges (F-VOL-5,
  [views.md](drafts/views.md) Volume).
- Seq\*'s size gate (EC-125); an ensemble's Sequence node per model or per group (EC-349); track order.
- Selection: per-structure counts past three (EC-72); Superpose past five structures and the reference's pick.
- the compact width of a card and a pane (`viewerSpec.layout.compactBelowPx` is the viewer's); the floating pane's
  default size (420 × 480); the state tree page under 560 px ([views.md](drafts/views.md)).
- Home: the annotation offer and the params of the load actions besides Download structure
  ([formats.md](drafts/formats.md)).
- a transformer with a custom editor in the state tree goes through the editor registry ([views.md](drafts/views.md)).

## Drift

Besides the updates listed under Already answered:

- [packages.md](drafts/packages.md) What `@molstar/ui` gains: "`ParamsForm` today draws flat fields only" → it draws
  every type (`packages/ui/src/components/params/params-form.tsx`); left is G-33.
- [visual-language.md](drafts/visual-language.md) B10: "what `@molstar/ui` still lacks" at 180 → the narrow form is
  built (its own Proposed additions).
- [views.md](drafts/views.md) Scene sketch: facts on a second line under a structure → one line, on the label's
  (visual-language B6).
- [views.md](drafts/views.md) Home sketch: "Provider ›", "Options ›" sub-folds → the form's own groups (its own text).
- [views.md](drafts/views.md) Stage chrome: Show as opens Selection → G-79.
- [views.md](drafts/views.md) History and Log: newest first, struck through → G-97.
- [views.md](drafts/views.md) mock names: `Mocks/Stage`, `Mocks/Trajectory`, `Mocks/Extension places` do not exist (the
  trajectory is in `Mocks/Sequence`).
- [features.md](drafts/features.md) F-SEL-10: the bar lacks Color, Show as, Hide (views has them).
- [features.md](drafts/features.md) F-SEQ-1 "over the canvas top" → G-102; F-VOL-3 "a marker per level" on one plot →
  G-105; F-EXPORT-3 "128–8192 px" → G-95; F-HIST-1 a failed run vs a failed cell → G-100.
- [edge-cases.md](drafts/edge-cases.md) EC-226: a plot never overwrites the selection → G-80.
- [extensions.md](drafts/extensions.md) Defaults, Conditional tab: "the extension's label as its tooltip" → G-115; Model
  Archive's themes → G-114.
- [storybook.md](drafts/storybook.md) The tree: batch lists as planned (batch 2 played; Trajectory, Measurements,
  Extension places never built; Model Archive and Command language mocks exist) → G-17.
