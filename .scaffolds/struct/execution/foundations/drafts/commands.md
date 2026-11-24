# Commands: one definition per operation, run the same way by the UI, a key, a host and a test

**Provisional: for review with the other drafts.**

## Intent

Everything the plugin can do is a command (F-CMD-1). The default UI, a custom UI, a key, a link in a snapshot's
description, a URL parameter, a host's script and a test all reach the plugin through the same commands, with the same
checks, the same results and the same undo. So the UI is a thin layer: a button is a command id; a panel's edit is a
command run; a host that writes its own UI loses nothing.

This draft is the plugin's command surface: what a command is, how ids are formed, the list by area, what each kind of
command changes, targets, results and errors, keys, how commands show in the command menu (including the commands
whose parameters need their own UI), how a host and a test run them, and how runs become history steps. Agent tools
are not in this version (F-CMD-16); everything stays reachable by command so they can be added on the same surface.

## Precedents

- **`@molstar/ui`'s command layer** (the base, reused as is): `CommandDefinition`, `CommandManager` (registry, lazy
  commands, query, `open` with an invocation, outcomes, recents, shared group arguments; one run at a time today), the invocation as a sentence, the formats
  port, the keymap with three layers and scopes, `KeysModel` and `HelpView`, the command menu with its Options fold,
  its own forms (`forms`) and field editors by format (`fieldViews`). Taken whole; what Struct\* adds is above it
  (results, effects, history, targets), and additions to `@molstar/ui`: `run(id, args)` without an invocation,
  concurrent `view` and `read` runs, the complete params form (Consequences).
- **The Mol\* plugin engine's commands**: a small set of global, untyped events (focus, highlight, camera). Not taken:
  they are not user-facing, have no titles, params or results; they stay inside the wrapped engine.
- **Editor command palettes** (VS Code: one registry, ids, `when` clauses, keybindings in layers with a user layer
  winning): taken, the registry with enablement and layered keys. Not taken: string-only arguments; ours are typed
  params with forms.
- **Blender's operators** (an operator has typed properties; its "adjust last operation" panel edits the last run's
  properties): taken, typed params with defaults and a form for all of them. Not taken: re-running the last operation
  with new values as an undo-and-redo; a failed or edited run here is a new run.

## Decision

### One definition

A Struct\* command is a `@molstar/ui` `CommandDefinition` over the plugin's context, with the fields Struct\* needs
beside it. There is no second layer of "operations" under the commands: the typed host helpers (`plugin.api.<area>.<fn>`)
are generated from the same definitions and run the same command.

`StructCommand` is defined once, in [composition.md](composition.md) (A feature): a `@molstar/ui`
`CommandDefinition` plus `effect`, `safe`, `cancellable`, `reshapes`, `view`, `dryRun`, `coalesce`, `needs`, `record`.
A run gets the plugin's context and an `AbortSignal` and returns a typed `StructResult<R>` (Results and errors, below).

- **The plugin's definitions contain no views.** A command's own form, a field editor, an "open where it lives" card
  are the viewer's, mapped to command ids by the viewer spec ([composition.md](composition.md)). Why: the plugin runs
  in Node; a headless host never loads a view.
- **Every command that changes state declares its effect**, and the runner enforces it: a `read` or `output` command
  that commits is a bug the runner reports (`struct.command.effect`) in development builds.

### Ids

- **`<area>.<verb>` or `<area>.<verb>-<noun>`**, lowercase, kebab-case words: `structure.set-assembly`,
  `component.add`, `selection.invert`, `camera.reset`. The area is a noun (what the command acts on), the verb first
  after the dot. Why: a reader sorts and finds by area; the palette's category is the area's title.
- **Extensions** use their id as the area: `anvil.add-membrane`, `assembly-symmetry.show-axes`, `kinemage.load`.
  An extension never adds commands to a built-in area (EC-12: a duplicate id fails creation naming both owners).
- **Generated commands** (F-CMD-11: per query, entity, chain, residue, element) are made on demand by `@molstar/ui`'s
  lazy commands, ids `<base>.<kind>.<key>` (`selection.set.chain.A`, `selection.set.entity.2`); a key or override
  naming one is accepted before anything is loaded (EC-10).
- **Ids are stable** once agreed: keys, overrides, links in snapshot descriptions and the record name them. A renamed
  command keeps its old id as an alias for one minor version, with a warning.

### Effects

| Effect | What a run may change | Saved in a session |
|---|---|---|
| `commit` | the document: data, scene options, the look, layers, named selections, sequences, presets' results; one engine transaction with a checkpoint | yes |
| `view` | what is looked at: camera, live selection, focus, the current snapshot step, playback, layout, mode; also the snapshot list's edits (authoring the story) | camera and the current step in `view`; the snapshot list in `snapshots`; the rest no |
| `transient` | previews, highlight, hover, marks | no |
| `read` | nothing; returns data (`scene.describe`, `trajectory.get`) | — |
| `output` | nothing in the plugin; returns a file or bytes (`export.image`, `session.save`) | — |
| `history` | the history itself (`history.undo`, `history.redo`) | — |

What is undone, and what has its own short history instead, is plugin-context.md's undo table (Commands and undo):
commits and opening or clearing a session are undone; the camera (`camera.back`), the live selection
(`selection.previous`), focus and the snapshot list are not. How a commit runs (one engine transaction, a checkpoint,
a dry run for pure commands, previews as overlays) is described there too.

### The commands by area

The first list, from the features. Params are `@molstar/ui` params (`PD`); *sentence* means the flat params read as a
sentence in the menu; *own form* means the viewer draws a form for it (§Custom parameter UI).

| Area | Commands | Effect | Features |
|---|---|---|---|
| `data` | `load-entry` (sentence: "Load [ids] from [source]"), `load-url`, `load-data`, `load-files`, `load-trajectory`, `load-volume`, `load-mvs`, `load-svs`, `run-action` (a registry load action) | commit | F-LOAD-1…9 |
| `session` | `open` (a file, a URL, or `{ from: 'storage', id }`), `save` (output: a file, or `{ to: 'storage' }`), `clear`, `restore-light` (the light restore: persistence.md), `share-link` (output: a link to an entry and a view; F-SESS-10), `open-remote`, `save-remote`, `list-remote` (read), `remove-remote` | commit (open, clear: one undo step) / output | F-SESS-2…10 |
| `snapshot` | `add`, `retake`, `remove`, `restore-removed`, `move`, `rename`, `set-description`, `apply`, `next`, `previous`, `play`, `stop`, `seek`, `set-transition`, `play-transition` | view (list edits: saved, not undone; apply, play, seek: viewing) | F-SNAP-1…5 |
| `scene` | `set-visibility` (any scene node by ref: the rows' eye), `describe` (read: the scene in words) | commit / read | F-SCENE-6, F-SCENE-9 |
| `structure` | `apply-preset` (with `mode`: replace, keep-mine, add; [presets.md](presets.md)), `apply-style` (quick styles), `set-assembly`, `set-symmetry`, `set-bonds`, `show-unit-cell`, `transform`, `reset-transform`, `remove`, `compute-properties` | commit | F-STRUCT-1…9 |
| `preset` | `save-current`, `remove-saved`, `export` | commit (storage for saved presets) | F-STRUCT-5 |
| `component` | `add`, `modify`, `rename`, `set-visibility`, `remove`, `list` (read) | commit | F-COMP-1…5, F-SCENE-6 |
| `contents` | `get` (read), `set-visibility` (entities, chains, hidden contents) | commit | F-SCENE-7, F-COMP-5 |
| `representation` | `set` (own form: "Show [target] as [type]"), `update`, `remove`, `set-visibility`, `color` (own form: "Color [target] [color]"), `color-by` (own form: themes with legends), `set-palette`, `add-layer`, `update-layer`, `remove-layer`, `wiggle`, `hide` (the selection bar's Hide: the selection's part made invisible as a transparency layer) | commit | F-REPR-1…8 |
| `look` | `set`, `reset`, `get` (read) | commit | F-LOOK-1, 2 |
| `annotation` | `list` (read), `apply` | commit | F-ANNOT-1, F-LOAD-12 |
| `selection` | `set` (the group argument: set, add, remove, intersect), `add`, `remove`, `toggle` (a gesture's Cmd/Ctrl+click), `extend` (Shift+click: from the last picked), `all`, `clear` (offers Restore), `previous` (the selection history), `invert`, `around`, `expand`, `set-mode` (interact, select), `set-granularity`, `save-named`, `apply-named`, `remove-named` | view (live selection) / commit (named) | F-SEL-1…16 |
| `focus` | `set`, `clear`, `again`, `history` (read), `keep` ("Keep this view": the focus made a component with its look, so a session keeps it) | view / commit (`keep`) | F-FOCUS-1, 2, 8 |
| `highlight` | `set`, `clear`, `mark`, `unmark` | transient | F-FOCUS-4, 5 |
| `audio` | `play`, `toggle`, `pause`, `stop`, `close` | transient | F-SNAP-9 (markdown.md) |
| `hover` | `set`, `clear` (a host or a surface without a pointer sets the hover: the sequence band, a list; interaction.md) | transient | F-HOVER-1 |
| `camera` | `frame`, `reset`, `back` (the camera history), `orient`, `set-projection`, `snapshot` (read), `set`; each takes an optional `view` (default: the focused view, the only one in v6) | view | F-FOCUS-3, F-CANVAS-4, F-CANVAS-14 |
| `measurement` | `add-distance`, `add-angle`, `add-dihedral`, `add-label`, `add-orientation`, `add-plane`, `set-visibility`, `remove`, `list` (read), `set-options` | commit | F-MEAS-1…4 |
| `tool` | `set` (`measure`, `clip`, `move`, an extension's tool: a mode that claims canvas clicks), `clear` | view | F-MEAS-4, F-CLIP-1, F-MOVE-1 |
| `superposition` | `by-chains`, `by-tm-align`, `by-database`, `by-ligands`, `by-atoms`, `remove`, `list` (read) | commit | F-SUP-1, 2 |
| `trajectory` | `set-frame`, `play`, `stop`, `get` (read), `set-periodic` | view (frame, playback) / commit (periodic boxes) | F-TRAJ-1…4 |
| `volume` | `set-isovalue`, `set-representation`, `set-visibility`, `remove`, `set-streaming`, `color-from`, `transform`, `list` (read) | commit | F-VOL-1…7 |
| `particles` | `set-targets`, `set-frame`, `play`, `stop`, `set-visibility`, `remove` | commit / view | F-PART-1…4 |
| `shape` | `set-visibility`, `update`, `remove` | commit | F-SHAPE-1 |
| `state` | `get` (read), `update`, `apply`, `run-action`, `remove`, `set-visibility` (the raw state tree, by node selector) | commit | F-TREE-1, 2 |
| `clipping` | `add`, `update`, `remove`, `clear`, `list` (read), `keep-whole`, `release`, `show-cut` | commit | F-CLIP-1…6 |
| `move` | `start`, `end` (the handles; the transform itself is `structure.transform`, `volume.transform`) | view | F-MOVE-1 |
| `animation` | `play`, `stop`, `set` | view | F-ANIM-1 |
| `sequence` | `follow`, `set-style` (none, text, tracks), `add-track`, `remove-track`, `set-colors` | commit (tracks, colors) / view (follow, style) | F-SEQ-2…5 |
| `canvas` | `set` (the look of a view: lighting, background, quality, …: one command over the look's sections), `set-backend`, `toggle-xr` | commit (`set`: the look) / view (backend, XR: device) | F-CANVAS-5…7, F-CANVAS-12 |
| `view` | `open` (a card or tab at a section), `expand`, `fullscreen`, `reset-layout`, `show-tabs`, `next-theme` | view | F-SHELL-5…8, F-CMD-6, F-THEME-1 |
| `export` | `image` (with print size: mm or in at a DPI; a legend option), `copy-image`, `viewport` (output), `load-viewport` (view) | output | F-EXPORT-2…12 |
| `history` | `undo`, `redo` | history | F-HIST-1 |
| `settings` | `get` (read), `set` (device preferences, layout, keys: no undo step; the look of a view is `canvas.set`) | view | F-SET-1…3 |
| `storage` | `list` (read), `forget` (one kept item), `clear` (everything this viewer kept; asks inline once) | view | F-STORE-1…7 |
| `help` | `show` | view | F-CMD-14 |
| extensions | `anvil.*`, `assembly-symmetry.*`, `interactions.*`, `tunnels.*`, `connections.*`, `pae.*`, `kinemage.*`, `volseg.*`, `meshes.*`, `geometry.export`, `models.export`, `video.export`, `video.cancel`, `script.run`, `zenodo.list`, `zenodo.load` | as declared | F-EXT-* |

`view.open`, `view.expand`, `view.fullscreen`, `view.next-theme`, `help.show` and `move.*` need the page (`needs:
['page']`); headless they are `unavailable` with the reason, and a key or override naming them does not fail creation
headless (EC-242).

### Params

- **`@molstar/ui` params** (`PD`). Flat params (text, string selects, booleans, numbers) read as the sentence; every
  other param that is not hidden is an option, edited in the menu's Options fold (`ParamsForm`), set through the same
  invocation (`set(name, value)`). Defaults come from the params; an optional field left empty is absent ("absent =
  keep", below).
- **Desired state** (F-CMD-15): a switch takes the state wanted (`component.set-visibility { visible: false }`), never
  "toggle"; the UI's toggle is a run with the opposite of what the model says. The same call twice changes nothing and
  says so (`changed: false`, EC-9). Optional params absent keep what is there.
- **Loads take exactly one source** (`url`, `data`, `files`, `id`); two is `invalid` naming both (EC-244).
- **A select whose default is the empty choice** is asked for, never pre-filled (EC-3). **A file param** shows a file
  picker in the menu and takes `File`s or bytes headless (EC-4).
- **Reshaping**: a param that changes the shape of the others (a representation's type, a theme's name, a mapped
  union's name) is listed in `reshapes`; the invocation rebuilds the params and keeps the values that still fit.

### Targets

Most commands act on a **target**: a param of format `target`, read through `@molstar/ui`'s formats port by the
plugin's target reader (F-SEL-7…9, EC-5):

- `selection` (the live selection, the default where a command has one), `all`, `focus`;
- **keywords**: `protein`, `nucleic`, `ligand`, `water`, `ions`, `polymer`, `branched`, …;
- **addresses**: `A`, `A:12-40`, `A:12-40.CA`, `2` (an entity), a list (`A:12, B:30-35`);
- **node refs**: `@<node id>` or a node address in the session tree (`@data/1cbs/model/structure/polymer`), so a row's
  menu targets exactly its node;
- **queries** in the composed languages (MolScript, PyMOL, VMD, Jmol), the language field shown only while the text
  reads as a query; a broken query is explained with the position, never run. Every form is read into one serializable `Target` ([selection.md](selection.md)).

A target resolves per structure: in the **current structures** (F-STRUCT-8: the ones the person works on, by default
all visible ones). A target that matches nothing is `not-found` with the hint of what was searched; one that matches in
two structures where one was meant is `ambiguous`, asking which. Components hold targets, never atoms ([scene-model.md](scene-model.md), Components).

### Results and errors

```ts
type StructResult<T = unknown> =
  | { ok: true; changed: boolean; value?: T; message?: string; warnings?: StructIssue[] }
  | { ok: false; code: StructErrorCode; detail?: { code: string; data?: unknown }; message: string; hint?: string; field?: string; issues?: StructIssue[] };

type StructErrorCode = 'invalid' | 'blocked' | 'unavailable' | 'not-found' | 'ambiguous' | 'confirm' | 'aborted' | 'failed';
```

- **Runs never throw** to the caller: a throw inside `run` becomes `failed` with its message, the checkpoint restored
  (all or nothing, F-HIST-1). `field` names the param an error is about, so the sentence puts the caret there (EC-8).
- **`blocked`**: `when` refused (nothing loaded, a run in flight) with its reason (EC-6). **`unavailable`**: a need
  missing (no canvas, no page, no storage, no network). **`confirm`**: a destructive run (clearing a scene with unsaved
  steps, an undo past a turn's later steps) asks first; the UI asks and runs again with `confirm: true`; a host passes
  it. **`aborted`**: the signal was cancelled before the effect landed.
- **Issue codes** are stable strings, namespaced `struct.<area>.<what>` (`struct.data.unknown-format`,
  `struct.session.v5.unknown-kind`), listed in the plugin's spec; a message is for people, a code for programs.
- **What a run reports** (tasks, cancellation, the two code systems, the log): [reporting.md](reporting.md).
- **To the UI**: a result becomes `@molstar/ui`'s `CommandResult` (message, detail, undoable, data) on the manager's
  `outcomes`, and the status model shows it (F-LOG-2); a failure keeps the sentence open with its error.

### Running from a host or a test

`plugin.commands` is `@molstar/ui`'s `CommandManager` itself (plugin-context.md), with the `run` this design adds
to it (packages.md):

```ts
plugin.commands.run<R>(id: string, args?: object, options?: RunOptions): Promise<StructResult<R>>;
plugin.commands.group<R>(label: string, fn: () => Promise<R>): Promise<StructResult<R>>;   // one history step
plugin.commands.describe(id: string): { available: true } | { available: false; reason: string } | undefined;
interface RunOptions {
  origin?: 'person' | 'host' | 'url' | 'file' | 'link' | 'script';   // security.md's origins
  signal?: AbortSignal;              // the caller's cancellation (reporting.md)
  dryRun?: boolean;                  // what would change, changing nothing (commands with `dryRun`)
  confirm?: boolean; gesture?: string;
}
```

- **Concurrency** is plugin-context.md's: `view` and `read` runs go beside a running commit; commits queue.
- **`run` checks what the menu checks**: params validated against the definition (an unknown key or a value out of
  range is `invalid` naming the allowed ones, EC-246), `when`, `needs`, the formats, `check`; then runs.
- **`group`** runs several commands as one history step, all or nothing: a failure inside restores the checkpoint
  taken at the start and returns that failure.
- **Results are typed**: `plugin.api.<area>.<fn>` returns `StructResult<R>` with the command's own `R` (a load: the
  nodes it made; `selection.set`: the count and the target's normal form), so a custom UI reads results without casts.
- **`plugin.api.<area>.<fn>(params)`** is generated from the definitions with typed params and results:
  `plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] })` is `run('data.load-entry', …)`.
- **`plugin.settle()`** resolves once no run is in flight, no lazy part is loading and the engine's update queue is
  empty; tests wait on it, never on a fixed time.
- **The origin** says who asked: a load from the URL does not open the panel a person's load would (F-HOME-3); a link
  in a snapshot's description runs as `link` and only commands marked safe for links run from it (F-SNAP-6; the
  engine's link dialect and its table: markdown.md).

### History

- **A `commit` run is one step**; a group is one step; a run that commits nothing adds no step (EC-9).
- **Gestures coalesce** (EC-134): a slider drag, a handle drag, a levels drag run the same command many times with
  `gesture: <id>`; runs with the same `coalesce` key in one gesture are one step, its checkpoint taken at the first.
- **Undo is a command** (`history.undo`): refused with the reason while a run is in flight or a snapshot plays
  (EC-130); a step older than the window is "Too old to undo" (EC-131); past `config.history.maxCheckpointBytes`, the oldest checkpoints are
  dropped, said once (EC-132). How a step is kept (an engine checkpoint plus the plugin levels' revisions) is
  plugin-context.md's.
- **Seq\* edits** join the same stack as participants (F-HIST-2).
- **Changes outside commands** (an extension's raw engine work outside a command) mark earlier steps unsafe, and
  History says so (EC-133). An extension's raw engine work inside a command is that command's step.

### The log

Every run that is not `record: false` goes to the log model: id, title, origin, params summarized (large values as their
size), result, timing (F-LOG-1). The kept record of runs (F-HIST-6) is deferred; nothing here prevents it.

### Keys

- **On the command**: `shortcut` and `scope` (`@molstar/ui`'s keymap and scopes). Scopes here: `global`, `canvas` (the
  stage has focus), `panel:<tab id>`; the nearest scope wins, and one that cannot run never swallows the global one
  (EC-20).
- **Three layers**, last wins: the command's default, the host's (`StructPluginSpec.config.keybindings`, `null` removes
  a key), the person's remaps (kept through the preferences port; garbage or a throwing store keeps nothing, EC-22).
  Keys are the plugin's (DOM-free); the viewer forwards keydowns to `manager.handleKey`. Only the focused viewer reacts
  (EC-240).
- **Defaults**:

| Key | Command | Scope |
|---|---|---|
| mod+K, shift+mod+P | open the command menu (the viewer's) | global |
| mod+Z, shift+mod+Z | `history.undo`, `history.redo` | global |
| ? | `help.show` | global |
| mod+S | `session.save` (the file; the app's) | global |
| mod+O | `session.open` (a file picker; the viewer's) | global |
| mod+E | `view.open` the image export | global |
| M | `tool.set` (`measure`) | canvas |
| B, alt+← | `camera.back` | canvas |
| ← / → | `snapshot.previous`, `snapshot.next` | canvas |
| Escape | the escape ladder (the viewer's): end a tool, then `selection.clear` (with Restore), then `focus.clear`; never the camera | canvas |
| mod+A | `selection.all` | canvas |
| F | `camera.frame` (the selection, else everything) | canvas |
| R | `camera.reset` | canvas |

  The canvas's own bindings (rotate, zoom, clip, picking) are the engine's; commands never override them (F-CANVAS-8).

### In the command menu

- **Groups and categories**: a group per area that has many commands (Load, Select, Show as, Color by, Preset,
  Styles, Measure, Superpose, Camera, Export, View, Snapshots), nested where it helps (Select › By chain); categories
  are the areas' titles. Buttons that open a group (Preset, Styles) open the menu inside it.
- **Sentences** use `fields` hints: `data.load-entry` reads "Load [1cbs] from [PDB]"; `representation.set` "Show
  [selection] as [cartoon]"; `representation.color` "Color [ligand] [orange]"; `selection.set` "Select [A:12-40]",
  with the shared mode as toggles under the head (F-CMD-10).
- **Preview and count** (F-CMD-7): a command with a target previews it (highlight, transient) and counts it ("1
  residue · 20 atoms") through the manager's preview and count ports, after the browse delay (configurable: `viewerSpec.menu.browseDelayMs`).
- **Open where it lives** (F-CMD-6, ⌥↵): a command whose work needs a panel (picking in 3D, several steps: measuring by
  picking, superposing by atoms, the export card) has a `view` naming the card or tab and its section; the viewer
  opens it.

### Parameter UI everywhere

What the author asked to get right (EC-1, EC-2): a command's custom UI and a node's (a representation, a theme, a
volume) are the same problem, solved once. Every surface that edits params (the command menu's sentence and Options
fold, the scene inspector, Settings, a card) draws them with **one form** (`@molstar/ui`'s complete params form,
[packages.md](packages.md), The params form) and **one editor registry**, so a control looks and behaves the same
wherever a param appears, and an extension's editor shows up everywhere its param does.

**The registry** (`StructViewerSpec.editors`, built from the viewer's own and each extension's viewer part), looked up
in this order, the first match drawing:

1. **By command** (`forms[commandId]`, F-CMD-4): a command's own form under its sentence: `representation.set` (a grid
   of type tiles with size, quality and opacity), `representation.color-by` (themes grouped by category, painted on the
   structure as previews, with legends, plus a uniform color), `canvas.set` sections, `anvil.add-membrane`. A
   `@molstar/ui` `CommandFormView`. The input keeps the focus and the keys; Tab moves into the form and back; while a
   field the form names is active, the list draws no choices. A param only the form edits is hidden in the definition,
   so nothing else offers it.
2. **By provider** (`providers[registry:name]`): a representation type, a color or size theme, a volume
   representation, a custom property, from the engine's registries and so from an extension, contributes:
   - a **quick view** (one row: the type strip's tile, a theme's swatch strip and its two or three key params, a
     legend), drawn in the inspector's quick settings, the "Color by" form's tile and the selection's Style section;
   - an **editor** for its params, used in place of the generic form for that provider's params group (a PAE theme's
     cut-off with its plot, a membrane's thickness against its picture, a charge set with its source).
   A provider with neither gets the generic form of its params; nothing is lost, only plainer (EC-250).
3. **By field format** (`fieldViews[format]`): `color` (swatches and the data palette), `target` (keywords, examples,
   a query with its language), `node` (the scene's nodes of a kind), `file` (a picker and a drop target): every command
   and node param with that format.
4. **By param type** (`types[type]`): the controls of [packages.md](packages.md)'s table; the viewer overrides a type
   only where the generic control is not enough.

**One rule for non-flat params** (F-CMD-5): groups, mapped unions, object lists and conditioned params are drawn by
the complete form, in the command menu's Options fold (it scrolls within the menu's height; its head summarizes what
differs from the defaults) and in the inspector's "Options" fold alike. **Decision (recommended)**: no separate
dialog as the only editor; a command whose form is long and used often also gets a card (⌥↵), editing the same
invocation. A command never runs silently at defaults the person did not see. A mapped param switched to another name
keeps what carries over (opacity, color theme) and re-renders in place with the focus on the switch (EC-38, EC-249).

**Edits from a form are commands.** The inspector's form edits `representation.update` (or the node kind's update
command) with the changed path; a slider or a drag coalesces into one undo step at release (`coalesce`, History); a
text field commits on Enter or blur. A form never writes a model or the engine itself, so a custom UI that draws its
own controls runs the same commands (EC-42: an edit in flight is never overwritten by a change from elsewhere).

**A param no editor claims** shows its value read-only and "Open where it lives" when a node or command edits it
elsewhere, never "unsupported" (EC-248). Deep nesting at narrow widths: folds indent by one step and no further; past
two levels a group opens as its own page within the fold, with a back row (EC-251).

## Defaults

The command menu, its sentence, the Options fold and Help are `@molstar/ui`'s, unchanged: a modal over the stage (the
canvas stays live for previews), 24 px rows, the sentence as tokens a row tall, the fold closed by default (configurable: `viewerSpec.menu.optionsOpen`). What
Struct\* draws is its own forms (the type grid, the theme list with painted previews, the canvas sections) and the
field editors (swatches, targets).

**Mock**: `Struct*/Viewer/Design/Mocks/Commands` — the menu browsing (empty, a group, a search), a sentence with a target
(a query explained, a not-found), "Show as" with its tile grid, "Color by" with painted themes, a non-flat command in
the Options fold (a mapped union and an object list), "Color by" with an extension's theme and its own editor, a
param no editor claims, a blocked row with its reason, a failure kept open. Fake data, the
real `@molstar/ui` menu. **Precedent**: editor command palettes.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.keybindings` | none | the host's layer over the defaults | — |
| `config.history.limit`, `config.history.maxCheckpointBytes` | plugin-context.md's | one owner | — |
| `config.targets.languages` and the default language | [selection.md](selection.md)'s | target fields read queries in these | — |
| `viewerSpec.menu.browseDelayMs` | 80 ms (`@molstar/ui`) | preview where the highlight rests | any |
| `viewerSpec.menu.optionsOpen` | folded (closed) | the sentence first; the form on demand | open |
| `config.security.linkCommands` ([security.md](security.md); the `safe` flag on each definition) | `camera.*`, `focus.set`, `focus.clear`, `snapshot.apply`, `selection.set`, `highlight.*` | a description's link must not destroy (view and read only) | narrower |

## Rejected alternatives

- **Operations under commands** (an API of operations, commands generated from them): two names for one thing, two
  places for flags; the typed helpers give hosts the typed surface without a second layer.
- **Commands with views in the plugin**: the plugin must run in Node and a custom UI must not inherit our views.
- **Toggle commands**: not idempotent; a script or a link run twice undoes itself.
- **Throwing on failure**: a host would wrap every call; the result says why, with a code.

## Consequences

- The viewer registers command forms and field editors from its spec; an extension's viewer part adds its own.
- **`@molstar/ui` additions** (each the author's call, listed in [packages.md](packages.md)):
  1. `CommandManager.run(id, args, options)`: run a command with given args without an invocation, with the same
     checks (`when`, the formats, `check`), returning its outcome. Today a command with params only runs through
     `open` and an invocation; with `signal` and `dryRun`.
  2. Concurrency: `view` and `read` runs beside a running commit (today one run at a time blocks the rest); commits
     queue (plugin-context.md, Commands and undo).
  3. The complete params form with its editor registry (by command, provider, field format, param type), so every
     surface draws params the same way and no param is "unsupported".
- The generated typed helpers need a build step or a typed command map per feature (`defineCommands` returning a
  typed record).
- Every feature's commands are tested headless: params validated, `when`, results, the effect checked against what
  changed, undo of each `commit` command (a conformance suite over the registry).
- Edge cases covered: EC-1…13, EC-20…23, EC-130…134, EC-240, EC-242, EC-244, EC-246, EC-248…251.

## Tensions

- **Settings as commits**: settings are preferences, not the document; whether `settings.set` is undoable is settled
  per setting (those that change the scene are, like the canvas; layout and keys are not).
- **The live selection as `view`**: never undone, as camera and focus; a named selection is `commit`. A person who
  loses a careful selection to a stray click has no undo; the selection history (F-SEL-12) is the answer, not undo.
- **Links run commands**: a snapshot's description is data from a file; only commands marked safe run from it.

## Self-check

The claim: one definition, run the same way by every caller. Negated: some callers need a different path (a drag that
must not check `when` sixty times a second, a URL load that must not open panels). The negated world is explained by
the run options (`gesture`, `origin`), not by a second path; a drag's checks are cheap and coalesced. Built: nothing
yet; planned with the first slice's commands and the conformance suite.

## In the specs

| Decision | Where |
|---|---|
| One definition, effects, the runner's checks | plugin › Commands |
| Ids and areas | plugin › Commands › Ids |
| Results, error and issue codes | plugin › Commands › Results |
| Targets and the target reader | plugin › Targets |
| History steps, groups, gestures | plugin › History |
| Keys and their layers | plugin › Keys |
| Command forms and field editors | viewer › Command forms |
| One editor registry (command, provider, format, type); edits from forms are commands | viewer › Parameter UI |
| The complete params form, one control per param type | ui (`@molstar/ui` forms spec) › Params form |

## Gate questions

1. **One definition** (no operation layer under the commands), typed helpers generated from it? Recommended yes.
2. **Non-flat params** edited in the menu's Options fold by the full `ParamsForm`, with a card by ⌥↵ only for the few
   long ones? Recommended yes, over a dialog card for every such command.
3. **The `@molstar/ui` additions** (`CommandManager.run` with args, a signal and a dry run; concurrent `view` and
   `read` runs beside a commit; the complete params form with its editor registry)? Recommended yes; public API
   changes (packages.md).
4. **Ids**: nouns as areas, `data.load-*` for loads, extensions by their id? Recommended yes.
5. **The live selection never undone** (a named one is), with its own history (Restore, `selection.previous`)?
   Decided (A5).
6. **The snapshot list's edits not undone** (one Restore for the last removal), opening a session undone? Recommended
   yes (plugin-context.md's undo table).
