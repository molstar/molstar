# Commands: one definition per operation, run the same way by the UI, a key, a host and a test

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
  its own forms (`forms`) and field editors by format (`fieldViews`), the params form drawing every `ParamDefinition`
  type, nested. Taken whole; what Struct\* adds is above it (results, effects, history, targets), and additions to
  `@molstar/ui`: `run(id, args, { signal, dryRun })` without an invocation, concurrency by effect, the editor registry
  (Consequences).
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
`CommandDefinition` plus `effect`, `safe`, `cancellable`, `reshapesScene` (its result changes the scene's shape), `view`, `dryRun`, `coalesce`, `needs`, `record`.
A run gets the plugin's context, an `AbortSignal` and its run's options (`origin`, `gesture`, `onProgress`: ui's
`CommandRunOptions`, `run`'s fourth argument) and returns ui's `CommandResult`, its `data` the typed `R`; the caller
gets ui's `RunOutcome<R>`, called `StructResult<R>` here (Results and errors, below).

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
  naming one is accepted before anything is loaded (EC-10). A part declares its prefixes statically
  (`StructFeature.generated: { prefix, key? }[]`, a lazy stub's too: an amendment, CMD's review, 2026-11-26), so they
  count before `init` and before a lazy part loads; `ctx.generated.register({ make, groups? })` makes them.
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
(`selection.previous`, `selection.restore`), focus and the snapshot list are not. How a commit runs (one engine
transaction, a checkpoint, a dry run for pure commands, previews as overlays) is described there too.

**The effect decides concurrency**, not each command's `when`: `view`, `transient` and `read` runs go beside a running
commit (a click, a camera move, a selection during a load); `commit` and `output` runs queue in order (an image never
shows half a commit); a `history` run is refused while a commit is in flight (EC-130). A command's `when` says only whether it can run at all (`Viewer/Command menu` (the mock retired)). A `view` command may queue a commit (the measure tool's finishing pick runs `measurement.add`) only when it declares so (`queues: true` on the definition): the commit is its own run and step, never the view run's; conformance fails any other view run that adds a step, and a declared one whose document differs from what its last queued step left, or whose undone steps do not restore it (an amendment, CMDS, 2026-11-26).

### The commands by area

The first list, from the features. Params are `@molstar/ui` params (`PD`); *sentence* means the flat params read as a
sentence in the menu; *own form* means the viewer draws a form for it (Custom parameter UI, below).

| Area | Commands | Effect | Features |
|---|---|---|---|
| `data` | `load-entry` (sentence: "Load [ids] from [source]"; v5's `DownloadStructure` flat: `source`, `ids`, `provider`, the server's `variant` or `encoding`, `asTrajectory`, `type`, `preset`, `visuals`), `load-url`, `load-data`, `load-files`, `load-trajectory`, `load-volume` (v5's `DownloadDensity`: `source`, `id`, `provider`, `type`, `detail`), `load-mvs`, `load-svs`, `run-action` (a registry load action); each takes `copy?: boolean`: what is already loaded is said and nothing changes (EC-50) unless `copy: true`, which the result's status line offers ("Load a copy") | commit | F-LOAD-1…9 |
| `session` | `open` (a file, a URL, or `{ from: 'storage', id }`), `save` (output: a file, or `{ to: 'storage' }`), `keep-light` (`safe`, view: the light restore's slot only, held files left out; `core.behavior.keep-light` runs it, persistence.md), `export-mvs` (output: the scene as a MolViewSpec file, lossy, what it cannot say listed in the report; deferred, F-SESS-11), `clear`, `restore-light` (the light restore: persistence.md), `share-link` (output: a link to an entry and a view; F-SESS-10), `open-remote`, `save-remote`, `list-remote` (read), `remove-remote` | commit (open, clear: one undo step) / output | F-SESS-2…10 |
| `snapshot` | `add` (`include`: data, scene, camera by default), `retake`, `remove`, `restore-removed`, `move` (drag to reorder), `rename`, `set-key` (`{ key, to }`: the `#key` links in other descriptions renamed with it), `set-description`, `set-duration` (`{ key?, ms }`: no `key` sets the list's delay; `ms: null` returns a step to it), `clear` (the command menu only; asks), `apply`, `next`, `previous`, `play`, `stop`, `seek`, `set-transition`, `play-transition` | view (list edits: saved, not undone; apply, play, seek: viewing) | F-SNAP-1…5 |
| `scene` | `set-visibility` (any scene node by ref: the rows' eye), `describe` (read: the scene in words), `pick` (read: what is under a point or along a ray of a view, a target at a level and its label; a view's own pick, the measure tool's; an amendment, CMDS, 2026-11-26), `read-node` (read: a node's own params and their definition, what a view's form edits; `null` for a node without params; the tree's picked row is the view's state, not the plugin's: G1-2, SCENE, 2026-11-26) | commit / read | F-SCENE-5, F-SCENE-6, F-SCENE-9 |
| `structure` | `apply-preset` (`{ target, preset, params?, mode }`, `mode`: `keep-mine` (`config.presets.applyMode`), replace, add; [presets.md](presets.md); a preset with params applies at its defaults; the hierarchy presets `default`, `all-models`, `unit-cell`, `supercell`, `crystal-contacts`, `crystal-symmetry` are the structure menu's rows, not the Preset menu's), `apply-style` (`{ style }`: v5's quick styles Default and Illustrative, and Stylized: the look's light and the canvas's outline, occlusion and shadow in one step; the Styles group's rows `structure.apply-style.<id>`), the Preset group's rows `structure.apply-preset.<id>` (generated per representation preset: thumbnail, description, a pure one's hover preview; the mode the group's shared argument; LOOKS, 2026-11-26), `set-assembly`, `set-symmetry`, `set-bonds`, `show-unit-cell`, `transform`, `reset-transform`, `remove`, `compute-properties` (`params` by property), `list-properties` (read: the custom properties that apply, with their state, a failure's issue, their params), `apply-hierarchy` (`{ structure, preset, params? }`: v5's Source panel's hierarchy preset on a loaded structure, the engine's presets, its trajectory made again with the plugin's representation preset, one step) | commit | F-STRUCT-1…9 |
| `preset` | `save-current`, `remove-saved`, `export` | commit (storage for saved presets) | F-STRUCT-5 |
| `component` | `add`, `modify`, `rename`, `set-visibility`, `remove`, `list` (read) | commit | F-COMP-1…5, F-SCENE-6 |
| `contents` | `get` (read), `set-visibility` (entities, chains, hidden contents) | commit | F-SCENE-7, F-COMP-5 |
| `representation` | `set` (own form: "Show [target] as [type]"), `update` (`{ ref, path, value }`: the changed path), `remove`, `set-visibility`, `color` (own form: "Color [target] [color]": the sentence, compiled into a color layer; the selection bar and the Selection section run it), `color-by` (own form: themes with legends), `set-palette`, `add-layer`, `update-layer`, `move-layer` (`{ ref, to }`: a layer's order in its stack), `remove-layer`, `clear-layers` (`{ target? }`: every layer of a structure or over a target), `wiggle` (`{ target?, mode, scale? }`: v5's Dynamics, Uncertainty as wiggle layers over B-factor bands, Clear; `wiggle` is a layer kind; LOOKS, 2026-11-26), `hide` (the selection bar's Hide: the selection's part made invisible as a transparency layer), `show` (takes back the hide at the target's place, else a `clear` over the part a wider hide covers: hide then show is the same look; an amendment, CMDS, 2026-11-26). A layer of the same place and kind is replaced (a second color on the same atoms); other kinds stack ([themes.md](themes.md)) | commit | F-REPR-1…8 |
| `look` | `set`, `reset`, `get` (read), `load-themes` (read: every engine color theme in the catalog, v5's list) | commit | F-LOOK-1, 2 |
| `annotation` | `list` (read), `apply`, `offer` (`{ structure }`: the offer once per structure in the run, `models.annotations`; view) | commit / view (`offer`) | F-ANNOT-1, F-LOAD-12 |
| `selection` | `set` (the group argument: set, add, remove, intersect), `add`, `remove`, `toggle` (a gesture's Cmd/Ctrl+click), `extend` (Shift+click: from the last picked; a plain add with none), `all`, `clear` (offers Restore), `previous` (the selection history), `restore` (`{ index }`: an entry of the selection history; Restore is `0`), `invert`, `around`, `expand`, `set-mode` (interact, select), `set-granularity`, `save-named` (an existing name is replaced), `apply-named`, `remove-named` | view (live selection) / commit (named) | F-SEL-1…16 |
| `focus` | `set`, `clear`, `again`, `history` (read), `keep` ("Keep this view": the focus made a component with its look, so a session keeps it) | view / commit (`keep`) | F-FOCUS-1, 2, 8 |
| `highlight` | `set` (`{ channel, target }`), `clear` (`{ channel? }`), `mark` (`{ owner, target, tone?: 'primary' \| 'secondary', dim? }`: a plot's box), `unmark` (`{ owner, target? }`: closing a pane clears its owner's marks) | transient | F-FOCUS-4, 5 |
| `audio` | `play`, `toggle`, `pause`, `stop`, `close` | transient | F-SNAP-9 (markdown.md) |
| `hover` | `set` (`{ target \| null, surface? }`), `clear` (`{ surface? }`): a host or a surface without a canvas pointer sets the hover: the sequence band, a list, a plot's crosshair ([interaction.md](interaction.md)) | transient | F-HOVER-1 |
| `camera` | `frame`, `reset`, `back` (the camera history), `orient`, `set-projection`, `snapshot` (read), `set`, `save-view` (`{ name }`: the camera kept under a name in the document, a name again replacing it, restored by `set`; commit; an amendment, CMDS, 2026-11-26); each takes an optional `view` (default: the focused view, the only one in v6) | view / commit (`save-view`) | F-FOCUS-3, F-CANVAS-4, F-CANVAS-14 |
| `measurement` | `add-distance`, `add-angle`, `add-dihedral`, `add-label`, `add-orientation`, `add-plane`, `add` (`{ kind, targets? }`: one entry for the six, a view's one form), `set-visibility`, `remove`, `list` (read), `set-options`; the measure tool: `start` (`{ kind, from? }`), `pick` (`{ target }`: the last one runs `add`), `cancel` (amendments, CMDS, 2026-11-26) | commit / view (the tool) | F-MEAS-1…4 |
| `tool` | `set` (`{ tool, args? }`: `measure` with `{ kind }`, an extension's tool: a mode that claims canvas clicks; the one on ends first), `clear`, `pick` (`{ target }`: what a canvas click runs while one is on; a part declares its tools, `StructFeature.tools`: G1-1, SELECTION, 2026-11-26) | view | F-MEAS-4, F-CLIP-1, F-MOVE-1 |
| `superposition` | `by-chains`, `by-tm-align`, `by-database`, `by-ligands`, `by-atoms`, `remove`, `list` (read) | commit | F-SUP-1, 2 |
| `trajectory` | `set-frame`, `play`, `stop`, `set-options` (`{ mode: 'loop' \| 'palindrome' \| 'once', secondsPerPass }`, outside `play`), `get` (read), `set-periodic` | view (frame, playback, options) / commit (periodic boxes) | F-TRAJ-1…4 |
| `volume` | `add-representation`, `set-representation`, `set-isovalue`, `set-visibility`, `remove`, `set-streaming`, `color-from`, `transform`, `list` (read); shapes below | commit | F-VOL-1…7 |
| `particles` | a list loads through `data.load-*` (its source form as the load's `params`); `add-representation` (`{ list, type }`: the list's "…" Add representation), `set-representation` (`{ ref, type?, params? }`: the type, the color and size themes, any param; a type change keeps what carries over), `set-targets` (`{ ref, targets }`: each target, by id or name, given a file, a PDB id or a URL, or `null` for the format's own), `set-source` (`{ ref, params }`: the format's read params; the list is read again, its representations kept), `set-frame`, `play`, `stop`, `set-options` (`{ ref, mode?, secondsPerPass? }`, as `trajectory.set-options`), `set-unit-cell` (`{ ref, visible?, color?, opacity? }`), `set-tiles` (`{ ref, follow?, budget?, maxParticles?, occlusion? }`), `stream-tiles` (`{ view? }`: each following list's tiles in the view's camera within the budget; transient, unrecorded: `particles.behavior.tiles-follow-camera` runs it), `focus` (`{ ref, particle? }`: the camera on the list or one particle), `transform`, `reset-transform`, `set-visibility`, `remove`, `list` (read) | commit (representations, targets, source, cell, tiles, transform, visibility) / view (frame, playback, options, focus) | F-PART-1…13 |
| `shape` | `set-visibility`, `update`, `remove` | commit | F-SHAPE-1 |
| `state` | `get` (read), `update` (`{ ref, path?, params, force? }`: the state tree page's Update is one step; `force: true` retries a failed cell, not a step; an Update of a failed cell is refused and the cell keeps its values), `apply`, `run-action`, `remove`, `set-visibility` (the raw state tree, by node selector); the page's reads `applicable`, `read-params` and its fold `set-collapsed` (view, no step) | commit | F-TREE-1, 2 |
| `clipping` | `add`, `update`, `remove`, `clear`, `list` (read), `keep-whole`, `release`, `show-cut` | commit | F-CLIP-1…6 |
| `move` | `start`, `end` (the handles; the transform itself is `structure.transform`, `volume.transform`) | view | F-MOVE-1 |
| `animation` | `play`, `stop`, `set` | view | F-ANIM-1 |
| `sequence` | `set-chains` (`{ structure?, chains: 'all' \| ids, apart? }`: the Sequence node's chain checklist and search; `structure` the band's by default), `follow` (`{ on }`), `set-legend` (`{ visible }`), `set-style` (none, text, tracks), `add-track`, `remove-track`, `set-colors`; the node's eye is `scene.set-visibility`; its follow and legend are in the node's inspector | commit (chains, tracks, colors) / view (follow, legend, style) | F-SEQ-2…5 |
| `canvas` | `set` (the look of a view: lighting, background, quality, …: one command over the look's sections), `set-shown-background` (`{ view?, color: Color \| null }`: drawn over the look's background, never saved; `look.behavior.background-follows-ui` runs it), `set-backend`, `toggle-xr` | commit (`set`: the look) / view (shown background, backend, XR: device) | F-CANVAS-5…7, F-CANVAS-12 |
| `view` | `open` (`{ view, section?, context? }`: a tab, a card or a stage pane, at a section; the rail's presses), `show-section` (`{ view, section }`: a section expanded, the selection bar's Color), `back` (`{}`: a card or a pane in the panel's place returns to the panel), `close` (`{ pane }`: its marks cleared), `pop-out` (`{ pane }`), `dock` (`{ pane }`: a stage pane floating over the canvas, or back in the panel's place), `expand`, `fullscreen`, `reset-layout`, `show-tabs`, `next-theme`; every caller (the rail, Back, a host's own rail) runs these, never a step | view | F-SHELL-5…8, F-SHELL-17, F-CMD-6, F-THEME-1 |
| `export` | `image` (an `ImageRequest`, [canvas.md](canvas.md): `size` a preset or `{ width, height, unit?: 'px' \| 'mm' \| 'in', dpi? }`, `crop`, `overlays: { axes?, scale?, legend? }`; `dryRun` answers the size, the tiles and the frame without rendering), `copy-image`, `viewport` (output), `load-viewport` (view) | output | F-EXPORT-2…12 |
| `history` | `undo`, `redo`, `go` (`{ step }`: History's Undo to and Redo to) | history | F-HIST-1 |
| `settings` | `get` (read), `set` (`{ area, values }`, an area per group of the Settings page: device preferences, layout, a feature's group; a key remap is `behavior.update` of `core.behavior.keys`; no undo step; the look of a view is `canvas.set`, representation quality the scene's look) | view | F-SET-1…3 |
| `behavior` | `list` (read), `register` (`{ behavior, params? }`: a host's code, never `safe`), `update` (`{ id, params }`: checked by its params), `set-enabled` (`{ id, on }`), `unregister` (`{ id }`), `reset` (`{ id? }`: the composition's on/off and params, the kept preference forgotten); [composition.md](composition.md), Behaviors | view (preferences; no undo step) | F-COMPOSE-9 |
| `storage` | `list` (read), `forget` (one kept item; forgetting Settings resets the running values), `clear` (Forget everything: the only one that asks) | view | F-STORE-1…7 |
| `help` | `show` | view | F-CMD-14 |
| extensions | `anvil.*`, `assembly-symmetry.*`, `interactions.*`, `tunnels.*`, `connections.*`, `pae.read`, `pae.fetch`, `pae.show` (`{ structure, target? }`: the pane opened at a structure, a box at the target), `pae.set-strips` (`{ on }`: the confidence strips), `kinemage.*`, `volseg.*`, `meshes.*`, `geometry.export`, `models.export`, `video.export`, `script.run` (the Console's dialect, Clear and Import are its view state, not commands), `zenodo.list`, `zenodo.load` | as declared | F-EXT-* |

`view.*`, `help.show` and `move.*` need the page (`needs: ['page']`); headless they are `blocked` with the
reason, and a key or override naming them does not fail creation headless (EC-242).

**The shapes** of every command, the table's ids with their args and results (`Ref` is a scene node's ref, bare: the
`@` prefix belongs to a target's text form only; structure-level commands name it `structure`, a node's eye `node`):

```ts
type Cmd<A, R = void> = { args: A; result: R };   // NoArgs: no args; Copy: `{ copy?: boolean }`; TargetInput: a `Target` or its text

interface StructCommandTable {
  // data: each load takes exactly one source; `copy` loads what is already loaded again.
  'data.load-entry': Cmd<LoadEntryArgs & Copy, LoadResult>;
  'data.load-url': Cmd<LoadUrlArgs & Copy, LoadResult>;
  'data.load-data': Cmd<LoadDataArgs & Copy, LoadResult>;
  /** The one files dispatcher (sessions, MolViewSpec, SeqViewSpec, scripts, data). */
  'data.load-files': Cmd<LoadFilesArgs & Copy, LoadFilesResult>;
  'data.load-trajectory': Cmd<LoadTrajectoryArgs & Copy, LoadResult>;
  'data.load-volume': Cmd<LoadVolumeArgs & Copy, LoadResult>;
  'data.load-mvs': Cmd<LoadMvsArgs & Copy, LoadResult>;
  'data.load-svs': Cmd<LoadSvsArgs & Copy, LoadResult>;
  'data.run-action': Cmd<{ action: string; params?: object } & Copy, LoadResult>;

  // session
  'session.open': Cmd<SessionOpenArgs, SessionOpenReport>;
  'session.save': Cmd<SessionSaveArgs, SavedFile>;
  /** Deferred (F-SESS-11): lossy, what it cannot say listed in the report. */
  'session.export-mvs': Cmd<NoArgs, SavedFile>;
  'session.clear': Cmd<{ confirm?: boolean }>;
  'session.restore-light': Cmd<NoArgs, SessionOpenReport>;
  /** The light restore's slot only (safe, view; debounced by the store): what `core.behavior.keep-light` runs. */
  'session.keep-light': Cmd<NoArgs>;
  'session.share-link': Cmd<{ entry?: string; view?: boolean }, { url: string }>;
  'session.open-remote': Cmd<{ server?: string; id: string }, SessionOpenReport>;
  'session.save-remote': Cmd<{ server?: string; title?: string }, { id: string }>;
  'session.list-remote': Cmd<{ server?: string }, readonly { id: string; title: string; time: number }[]>;
  'session.remove-remote': Cmd<{ server?: string; id: string }>;

  // snapshot: list edits are saved, not undone; apply, play, seek are viewing.
  'snapshot.add': Cmd<{ title?: string; description?: string; include?: readonly SessionLevel[] }, { key: string }>;
  'snapshot.retake': Cmd<{ key: string }>;
  'snapshot.remove': Cmd<{ key: string }>;
  'snapshot.restore-removed': Cmd<NoArgs>;
  'snapshot.move': Cmd<{ key: string; to: number }>;
  'snapshot.rename': Cmd<{ key: string; title: string }>;
  /** The `#key` links in other descriptions renamed with it. */
  'snapshot.set-key': Cmd<{ key: string; to: string }>;
  'snapshot.set-description': Cmd<{ key: string; description: string }>;
  /** No `key`: the list's delay; `ms: null` returns a step to it. */
  'snapshot.set-duration': Cmd<{ key?: string; ms: number | null }>;
  'snapshot.clear': Cmd<{ confirm?: boolean }>;
  'snapshot.apply': Cmd<{ key: string }>;
  'snapshot.next': Cmd<NoArgs>;
  'snapshot.previous': Cmd<NoArgs>;
  'snapshot.play': Cmd<{ restart?: boolean; delayMs?: number }>;
  'snapshot.stop': Cmd<NoArgs>;
  'snapshot.seek': Cmd<{ key?: string; time?: number }>;
  'snapshot.set-transition': Cmd<{ key: string; transition: object | null }>;
  'snapshot.play-transition': Cmd<{ key?: string }>;

  // scene
  /** Any scene node by ref: the rows' eye. */
  'scene.set-visibility': Cmd<{ node: Ref; visible: boolean }>;
  'scene.describe': Cmd<{ hidden?: boolean }, string>;
  /** What is under a point or along a ray of a view: a target at a level and its label; `null` for nothing. */
  'scene.pick': Cmd<
    { view?: string; point?: readonly [number, number]; ray?: { origin: Vec3; direction: Vec3 }; granularity?: Granularity },
    { target: Target; label: string; position: Vec3 } | null
  >;
  /** A node's own params and their definition (a view's form, the inspector); `null` for a node without params. */
  'scene.read-node': Cmd<{ node: Ref }, { params: object; definition: PD.Params } | null>;

  // structure
  'structure.apply-preset': Cmd<
    { target?: TargetInput; preset: string; params?: object; mode?: PresetApplyMode },
    { nodes: readonly Ref[] }
  >;
  'structure.apply-style': Cmd<{ style: 'default' | 'illustrative' | 'stylized' }>;
  'structure.set-assembly': Cmd<{ structure: Ref; assembly: string }>;
  'structure.set-model': Cmd<{ structure: Ref; model: number }>;
  'structure.set-symmetry': Cmd<{ structure: Ref; symmetry: string; params?: object }>;
  'structure.set-bonds': Cmd<{ structure: Ref; provider: string; params?: object }>;
  'structure.show-unit-cell': Cmd<{ structure: Ref; visible: boolean }>;
  'structure.transform': Cmd<{ structure: Ref; matrix: Mat4 }>;
  'structure.reset-transform': Cmd<{ structure: Ref }>;
  'structure.remove': Cmd<{ structure: Ref }>;
  'structure.compute-properties': Cmd<{ structure: Ref; properties: readonly string[] }>;

  // preset (saved presets: storage)
  'preset.save-current': Cmd<{ target: TargetInput; title: string }, { id: string }>;
  'preset.remove-saved': Cmd<{ id: string }>;
  'preset.export': Cmd<{ id: string }, SavedFile>;

  // component
  /** A duplicate (the same structure and normalized target) returns the existing one, `changed: false`. */
  'component.add': Cmd<{ target: TargetInput; label?: string; structures?: readonly Ref[] }, { ref: Ref }>;
  'component.modify': Cmd<{ ref: Ref; by: 'union' | 'subtract' | 'intersect'; target?: TargetInput }>;
  'component.rename': Cmd<{ ref: Ref; label: string }>;
  'component.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'component.remove': Cmd<{ ref: Ref }>;
  'component.list': Cmd<{ structure?: Ref }, readonly { ref: Ref; label: string; target: Target }[]>;

  // contents
  'contents.get': Cmd<{ structure: Ref }, object>;
  'contents.set-visibility': Cmd<{ structure: Ref; target: TargetInput; visible: boolean }>;

  // representation; a layer of the same place and kind is replaced, other kinds stack.
  'representation.set': Cmd<{ target: TargetInput; type: string; params?: object }>;
  /** The changed path; a slider coalesces to one step by `ref` + `path`. */
  'representation.update': Cmd<{ ref: Ref; path: string; value: unknown }>;
  'representation.remove': Cmd<{ ref: Ref }>;
  'representation.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  /** "Color [target] [color]": compiled into a color layer. */
  'representation.color': Cmd<{ target: TargetInput; color: ColorInput }>;
  'representation.color-by': Cmd<{ target: TargetInput; theme: string; params?: object }>;
  'representation.set-palette': Cmd<{ palette: string | readonly ColorInput[] }>;
  'representation.add-layer': Cmd<
    { target: TargetInput; kind: StyleLayerKind; value: unknown; scope?: Ref },
    { ref: Ref }
  >;
  'representation.update-layer': Cmd<{ ref: Ref; value?: unknown; target?: TargetInput }>;
  'representation.move-layer': Cmd<{ ref: Ref; to: number }>;
  'representation.remove-layer': Cmd<{ ref: Ref }>;
  'representation.clear-layers': Cmd<{ target?: TargetInput; structure?: Ref }>;
  'representation.wiggle': Cmd<{ target?: TargetInput; mode: 'dynamics' | 'uncertainty' | 'clear'; scale?: number }>;
  /** The selection bar's Hide: a transparency layer. */
  'representation.hide': Cmd<{ target: TargetInput }>;
  /** Takes back what hid the target. */
  'representation.show': Cmd<{ target: TargetInput }>;

  // look (the scene's look defaults)
  'look.set': Cmd<{ values: object }>;
  'look.reset': Cmd<NoArgs>;
  'look.get': Cmd<NoArgs, object>;
  'look.load-themes': Cmd<NoArgs, { themes: number }>;

  // annotation
  'annotation.list': Cmd<{ structure: Ref }, readonly { id: string; title: string }[]>;
  'annotation.apply': Cmd<{ structure: Ref; id: string }>;
  /** The offer once per structure in the run (`annotation.behavior.offer-on-load` runs it); view. */
  'annotation.offer': Cmd<{ structure: Ref }>;

  // selection: the live selection is view; named selections commit.
  /** The group argument: set, add, remove, intersect. */
  'selection.set': Cmd<
    { target: TargetInput; op?: 'set' | 'add' | 'remove' | 'intersect'; granularity?: Granularity },
    { count: number; target: Target }
  >;
  'selection.add': Cmd<{ target: TargetInput }, { count: number; target: Target }>;
  'selection.remove': Cmd<{ target: TargetInput }, { count: number; target: Target }>;
  /** A gesture's Cmd/Ctrl+click. */
  'selection.toggle': Cmd<{ target: TargetInput }, { count: number; target: Target }>;
  /** Shift+click: from the last picked; a plain add with none. */
  'selection.extend': Cmd<{ target: TargetInput }, { count: number; target: Target }>;
  'selection.all': Cmd<NoArgs>;
  /** Offers Restore. */
  'selection.clear': Cmd<NoArgs>;
  'selection.previous': Cmd<NoArgs>;
  /** An entry of the selection history; Restore is `0`. */
  'selection.restore': Cmd<{ index: number }>;
  'selection.invert': Cmd<NoArgs>;
  'selection.around': Cmd<{ radius: number; wholeResidues?: boolean }>;
  'selection.expand': Cmd<{ by?: Granularity }>;
  'selection.set-mode': Cmd<{ mode: 'interact' | 'select' }>;
  'selection.set-granularity': Cmd<{
    gesture?: 'hover' | 'select' | 'measure' | 'focus' | 'lasso';
    level: Granularity;
  }>;
  /** An existing name is replaced (undoable). */
  'selection.save-named': Cmd<{ name: string; target?: TargetInput }>;
  'selection.apply-named': Cmd<{ name: string }>;
  'selection.remove-named': Cmd<{ name: string }>;

  // focus
  'focus.set': Cmd<{ target: TargetInput } & Partial<FocusOptions> & { radius?: number }>;
  'focus.clear': Cmd<NoArgs>;
  'focus.again': Cmd<{ index?: number }>;
  'focus.history': Cmd<NoArgs, readonly Target[]>;
  /** "Keep this view": the focus made a component with its look. */
  'focus.keep': Cmd<{ label?: string }, { ref: Ref }>;

  // highlight (transient)
  'highlight.set': Cmd<{ channel: string; target: TargetInput }>;
  'highlight.clear': Cmd<{ channel?: string }>;
  /** A plot's box: one owner, two tones. */
  'highlight.mark': Cmd<{ owner: string; target: TargetInput; tone?: 'primary' | 'secondary'; dim?: boolean }>;
  /** Closing a pane clears its owner's marks. */
  'highlight.unmark': Cmd<{ owner: string; target?: TargetInput }>;

  // hover (transient): a surface without a canvas pointer sets the hover.
  'hover.set': Cmd<{ target: TargetInput | null; surface?: string }>;
  'hover.clear': Cmd<{ surface?: string }>;

  // audio (markdown.md): one player per plugin.
  'audio.play': Cmd<{ src: string }>;
  'audio.toggle': Cmd<{ src?: string }>;
  'audio.pause': Cmd<NoArgs>;
  'audio.stop': Cmd<NoArgs>;
  'audio.close': Cmd<NoArgs>;

  // camera: each takes an optional `view` (default the focused view, the only one in v6).
  'camera.frame': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  'camera.reset': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  'camera.back': Cmd<{ view?: string }>;
  'camera.orient': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  'camera.set-projection': Cmd<{ view?: string; projection: 'perspective' | 'orthographic'; fov?: number }>;
  'camera.snapshot': Cmd<{ view?: string }, CameraState>;
  'camera.set': Cmd<{ view?: string; camera: Partial<CameraState>; durationMs?: number }>;
  /** A named camera in the document; a name again replaces it; restored by `camera.set`. */
  'camera.save-view': Cmd<{ name: string; view?: string }, { name: string; camera: CameraState }>;

  // measurement
  'measurement.add-distance': Cmd<{ a?: TargetInput; b?: TargetInput }, { ref: Ref }>;
  'measurement.add-angle': Cmd<{ a?: TargetInput; b?: TargetInput; c?: TargetInput }, { ref: Ref }>;
  'measurement.add-dihedral': Cmd<{ a?: TargetInput; b?: TargetInput; c?: TargetInput; d?: TargetInput }, { ref: Ref }>;
  'measurement.add-label': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.add-orientation': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.add-plane': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'measurement.remove': Cmd<{ ref: Ref }>;
  'measurement.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;
  'measurement.set-options': Cmd<{ values: object }>;
  /** One entry for the `add-*`: the targets in order, else the selection's. */
  'measurement.add': Cmd<{ kind: MeasureKind; targets?: readonly TargetInput[] }, { ref: Ref }>;
  /** The measure tool (view): a new start ends the one in progress. */
  'measurement.start': Cmd<{ kind: MeasureKind; from?: TargetInput }>;
  /** The measure tool on at its last kind (M). */
  'measurement.tool': Cmd<NoArgs>;
  'measurement.pick': Cmd<{ target: TargetInput }>;
  'measurement.cancel': Cmd<NoArgs>;

  // tool (a mode that claims canvas clicks)
  'tool.set': Cmd<{ tool: 'measure' | (string & {}); args?: Record<string, unknown> }>;
  'tool.clear': Cmd<NoArgs>;
  'tool.pick': Cmd<{ target: TargetInput }>;

  // superposition
  'superposition.by-chains': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-tm-align': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-database': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-ligands': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-atoms': Cmd<{ reference?: Ref; target?: TargetInput }>;
  'superposition.remove': Cmd<{ structure?: Ref }>;
  'superposition.list': Cmd<NoArgs, readonly { structure: Ref; rmsd: number }[]>;

  // trajectory: frame, playback, options are view; periodic boxes commit.
  'trajectory.set-frame': Cmd<{ structure?: Ref; frame: number }>;
  'trajectory.play': Cmd<{ structure?: Ref }>;
  'trajectory.stop': Cmd<{ structure?: Ref }>;
  'trajectory.set-options': Cmd<{ mode?: 'loop' | 'palindrome' | 'once'; secondsPerPass?: number }>;
  'trajectory.get': Cmd<{ structure?: Ref }, { frame: number; frames: number; playing: boolean }>;
  'trajectory.set-periodic': Cmd<{ structure: Ref; on: boolean; params?: object }>;

  // volume: a volume and each of its representations are scene nodes, by ref.
  'volume.add-representation': Cmd<{ volume: Ref; type: VolumeReprType; params?: object }, { ref: Ref }>;
  /** A type change keeps what carries over. */
  'volume.set-representation': Cmd<{ ref: Ref; type?: VolumeReprType; params?: object }>;
  /** A volume or one representation. */
  'volume.set-isovalue': Cmd<{ ref: Ref; value: number; unit: 'sigma' | 'absolute' }>;
  'volume.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'volume.remove': Cmd<{ ref: Ref }>;
  /** The Density row's eye is `{ on }`; `retry` fetches again after a failure. */
  'volume.set-streaming': Cmd<{
    structure: Ref;
    on?: boolean;
    view?: 'auto' | 'selection' | 'camera-target';
    radius?: number;
    detail?: number;
    channels?: StreamChannels;
    retry?: boolean;
  }>;
  'volume.color-from': Cmd<{ ref: Ref; source: Ref | null }>;
  'volume.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
  'volume.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;

  // particles: a list (`particles`) and each of its representations are scene nodes, by ref; a list loads by `data.load-*`.
  'particles.add-representation': Cmd<{ list: Ref; type: ParticleReprType; params?: object }, { ref: Ref }>;
  /** A type change keeps what carries over; `params` holds `colorTheme` and `sizeTheme` too. */
  'particles.set-representation': Cmd<{ ref: Ref; type?: ParticleReprType; params?: object }>;
  /** Each target by id or name; `source: null` returns it to the format's own. Refused (`blocked`) for a list read by tiles. */
  'particles.set-targets': Cmd<{ ref: Ref; targets: readonly { target: number | string; source: ParticleTargetSource | null }[] }>;
  /** The format's read params (the source form); the list is read again, its node and representations kept. */
  'particles.set-source': Cmd<{ ref: Ref; params: object }>;
  /** 0-based; one request in flight, the latest wins. */
  'particles.set-frame': Cmd<{ ref: Ref; frame: number }>;
  'particles.play': Cmd<{ ref: Ref }>;
  'particles.stop': Cmd<{ ref: Ref }>;
  'particles.set-options': Cmd<{ ref: Ref; mode?: 'loop' | 'palindrome' | 'once'; secondsPerPass?: number }>;
  'particles.set-unit-cell': Cmd<{ ref: Ref; visible?: boolean; color?: ColorInput; opacity?: number }>;
  /** A list read by tiles: follow the camera, particles per step, the cap drawn (0: none), occlusion culling. */
  'particles.set-tiles': Cmd<{ ref: Ref; follow?: boolean; budget?: number; maxParticles?: number; occlusion?: boolean }>;
  /** Each following list's tiles in the view's camera, within the budget; transient, unrecorded. */
  'particles.stream-tiles': Cmd<{ view?: string }>;
  /** The camera on the list, or on one particle (its index in the shown list; a nested one's path is not taken: VOLPART, 2026-11-26). */
  'particles.focus': Cmd<{ ref: Ref; particle?: number }>;
  'particles.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
  'particles.reset-transform': Cmd<{ ref: Ref }>;
  'particles.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'particles.remove': Cmd<{ ref: Ref }>;
  'particles.list': Cmd<NoArgs, readonly { ref: Ref; label: string; count: number; frames: number }[]>;

  // shape
  'shape.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'shape.update': Cmd<{ ref: Ref; params: object }>;
  'shape.remove': Cmd<{ ref: Ref }>;

  // state (the raw state tree)
  'state.get': Cmd<{ ref?: Ref }, object>;
  /** One step; `force` retries a failed cell (not a step); an Update of a failed cell is refused. */
  'state.update': Cmd<{ ref: Ref; path?: string; params: object; force?: boolean }>;
  'state.apply': Cmd<{ parent: Ref; transformer: string; params?: object }, { ref: Ref }>;
  'state.run-action': Cmd<{ ref: Ref; action: string; params?: object }>;
  'state.remove': Cmd<{ ref: Ref }>;
  'state.set-visibility': Cmd<{ selector: string; visible: boolean }>;
  'state.set-collapsed': Cmd<{ ref: Ref; collapsed: boolean }>;
  'state.applicable': Cmd<{ parent: Ref }, { actions: readonly Applicable[]; transformers: readonly Applicable[] }>;
  'state.read-params': Cmd<{ ref: Ref; transformer?: string; action?: string }, { definition: object; values: object }>;

  // clipping
  'clipping.add': Cmd<{ target?: TargetInput; params?: object }, { ref: Ref }>;
  'clipping.update': Cmd<{ ref: Ref; params: object }>;
  'clipping.remove': Cmd<{ ref: Ref }>;
  'clipping.clear': Cmd<NoArgs>;
  'clipping.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;
  'clipping.keep-whole': Cmd<{ ref: Ref; on: boolean }>;
  'clipping.release': Cmd<{ ref: Ref }>;
  'clipping.show-cut': Cmd<{ ref: Ref; on: boolean }>;

  // move (the handles; the transform is `structure.transform`, `volume.transform`)
  'move.start': Cmd<{ ref: Ref }>;
  'move.end': Cmd<NoArgs>;

  // animation
  'animation.play': Cmd<{ name?: string; params?: object }>;
  'animation.stop': Cmd<NoArgs>;
  'animation.set': Cmd<{ name: string; params?: object }>;

  // sequence: chains, tracks, colors commit; follow, legend, style are view.
  /** `{ structure?, chains: 'all' | ids, apart? }`. */
  'sequence.set-chains': Cmd<SequenceChains>;
  'sequence.follow': Cmd<{ on: boolean }>;
  'sequence.set-legend': Cmd<{ visible: boolean }>;
  'sequence.set-style': Cmd<{ style: 'none' | 'text' | 'tracks' }>;
  'sequence.add-track': Cmd<{ structure?: Ref; track: string; params?: object }>;
  'sequence.remove-track': Cmd<{ structure?: Ref; track: string }>;
  'sequence.set-colors': Cmd<{ structure?: Ref; theme: string; params?: object }>;

  // canvas: `set` is the look (commit); backend and XR are the device's.
  'canvas.set': Cmd<{ view?: string; look: CanvasLookPatch }>;
  /** Drawn over the look's background, never saved, no undo step; `null` draws the look's own. */
  'canvas.set-shown-background': Cmd<{ view?: string; color: ColorInput | null }>;
  'canvas.set-backend': Cmd<{ backend: 'auto' | 'webgpu' | 'webgl2' | 'webgl1' }>;
  'canvas.toggle-xr': Cmd<{ on: boolean }>;

  // view: the shell's navigation (`needs: ['page']`); never a step.
  'view.open': Cmd<{ view: string; section?: string; context?: object }>;
  'view.show-section': Cmd<{ view: string; section: string }>;
  'view.back': Cmd<NoArgs>;
  'view.close': Cmd<{ pane: string }>;
  'view.pop-out': Cmd<{ pane: string }>;
  'view.dock': Cmd<{ pane: string }>;
  'view.expand': Cmd<{ on?: boolean }>;
  'view.fullscreen': Cmd<{ on?: boolean }>;
  'view.reset-layout': Cmd<NoArgs>;
  'view.show-tabs': Cmd<{ on?: boolean }>;
  'view.next-theme': Cmd<NoArgs>;
  'view.legends': Cmd<{ show?: boolean }>;   // the legends over the canvas: shown, hidden, toggled; kept in layout

  // export (output)
  'export.image': Cmd<ImageRequest, ImageResult>;
  'export.copy-image': Cmd<ImageRequest>;
  'export.viewport': Cmd<{ view?: string }, SavedFile>;
  /** A view effect. */
  'export.load-viewport': Cmd<{ file: File | Uint8Array }>;

  // history
  'history.undo': Cmd<NoArgs>;
  'history.redo': Cmd<NoArgs>;
  /** History's Undo to and Redo to. */
  'history.go': Cmd<{ step: number }>;

  // settings (preferences; no undo step)
  'settings.get': Cmd<{ area?: string }, object>;
  /** An area per group of the Settings page: `device`, `layout`, a feature's group (keys: `behavior.update`). */
  'settings.set': Cmd<{ area: 'device' | 'layout' | (string & {}); values: object }>;

  // behavior (preferences; no undo step): composition.md, Behaviors
  'behavior.list': Cmd<NoArgs, readonly BehaviorInfo[]>;
  /** A host's behavior (code): never from a link or a session; its log line names the id. */
  'behavior.register': Cmd<{ behavior: StructBehavior; params?: object }>;
  'behavior.update': Cmd<{ id: string; params: object }>;
  'behavior.set-enabled': Cmd<{ id: string; on: boolean }>;
  'behavior.unregister': Cmd<{ id: string }>;
  /** Back to the composition's on/off and params; no `id`: every behavior. */
  'behavior.reset': Cmd<{ id?: string }>;

  // storage
  'storage.list': Cmd<NoArgs, readonly { store: string; id?: string; bytes: number; time: number }[]>;
  /** Forgetting `settings` resets the running values. */
  'storage.forget': Cmd<{ store: string; id?: string }>;
  /** Forget everything: the only one that asks. */
  'storage.clear': Cmd<{ confirm?: boolean }>;

  // help
  'help.show': Cmd<{ topic?: string }>;
}
```

The Density row's eye is `volume.set-streaming { on }`; a changed request keeps the old density until the new one
arrives; `retry: true` fetches again after a failure. A slice's axis and position, a direct volume's transfer function
and colors are its representation's params.

A particle representation's type is `ParticleReprType` (`spacefill`, `orientation`, `fibers`, `target`); a target's
source is `ParticleTargetSource` (`{ file }`: an asset of the session, `{ pdb }`: an entry id through
`config.data.providers`, `{ url, format? }`). A list loads like any file, its source form as the load's `params`
(formats.md); a target given by URL goes through the security policy as any read. Playing one list's frames stops a
structure's or another list's playback (one player at a time, F-TRAJ-2's rule).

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
- **A choice may carry its own `when`**: the registries answer per structure (a theme that applies to some of the
  target's structures is listed and marked "applies to some"; one that applies to none is absent), so a select's
  choices are filtered and marked by the target, not only the command (`Viewer/Command menu` (the mock retired), `Viewer/Scene` (the mock retired)).
- **Reshaping**: a param that changes the shape of the others (a representation's type, a theme's name, a mapped
  union's name) is listed in the definition's `reshapes` (param names; not `reshapesScene`, the command's own flag); the invocation rebuilds the params and keeps the values that still fit.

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
all visible ones). A target that matches nothing is `not-found` with the hint of what was searched. One that resolves
in two structures where one was meant: the target field's completion offers one row per structure; at run time it is
`invalid` on the `target` field, its hint and `allowed` naming them (`config.targets.ambiguous`). Components hold targets, never atoms ([scene-model.md](scene-model.md), Components).

### Results and errors

A Struct\* run returns `@molstar/ui`'s `RunOutcome<R>` (GATE 1, the author, 2026-11-25): no result type of its own,
one ui addition.

```ts
type StructResult<T = unknown> = RunOutcome<T>;   // @molstar/ui's, as it is:
//   | { ok: true; value?: T; message?: string; result: CommandResult }
//   | { ok: false; code: RunErrorCode; message: string; hint?: string; detail?: { code: string; data?: unknown }; field?: string; allowed?: string[] }
type RunErrorCode = 'not-found' | 'invalid' | 'blocked' | 'aborted' | 'failed';
interface CommandResult { message?; detail?; ops?; undoable?; data?;   // @molstar/ui's
  changed?: boolean;              // the addition (slice 1): false, nothing changed and no step was added (EC-9)
}
// The second ui addition (slice 1): `when` and `check` may return { message, code, data? } instead of a string; the
// outcome carries it as `detail` on `blocked` (from `when`) or `invalid` (from `check`).
// `describe(id)` returns such a refusal's `message` as `reason` and the object as `detail`.
```

- **`StructResult` is `RunOutcome`**; the mock writes it as `RunOutcome` with `result: StructCommandResult` (the
  `changed` field standing in until it lands): the two agree once ui's `CommandResult` has `changed`.
- **`changed` and `undoable`**: `changed: false` is never undoable (no step); changed but not undoable is a view
  change (camera, live selection). It stays a boolean: `SceneDiff` is the dry run's value, and what a run changed is
  read from the run's record or its events, by run id.
- **Three meanings folded into ui's codes** carry a mandatory `detail.code`, in the catalog: a need missing is
  `blocked` with `struct.command.needs-missing` (`data`: the needs); a target in several structures is `invalid` on
  `target` with `struct.target.ambiguous` and `allowed`; a destructive run without `confirm` is `invalid` on
  `confirm` with `struct.command.confirm-required`.

- **Runs never throw** to the caller: a throw inside `run` becomes `failed` with its message, its error's `code` and
  `data` as `detail`, the checkpoint restored (all or nothing, F-HIST-1). `field` names the param an error is about,
  so the sentence puts the caret there (EC-8).
- **`blocked`**: `when` refused (nothing loaded, a run in flight) or a need missing (no canvas, no page, no storage,
  no network: `needs` is read as part of `when`), with its reason (EC-6). **`invalid`**: the args, a format or
  `check` refused, with `field` and `allowed`; a target that resolves in several structures where one was meant is
  `invalid` on its `target` field, `allowed` naming them. **`aborted`**: the signal was cancelled before the effect
  landed.
- **A destructive run asks first, as the command's own step**: a command that would lose work (clearing a scene with
  unsaved steps, an undo past a turn's later steps) takes `confirm?: boolean` in its args; without it the run is
  `invalid` on the `confirm` field (`struct.command.confirm-required`), its message saying what would be lost. The UI
  draws that as the command's confirm card and runs again with `confirm: true`; a host passes it in its args.
  `confirm` is a declared param kept out of the sentence, so `run`'s unknown-key check accepts it (EC-246), and the
  assistant never fills it. Why not a run option, and why not the assistant: what a run would lose is about its args,
  and one option, or one filled field, would let a caller skip every confirmation at once.
- **Warnings are log entries**: what a run reports beside its result (a skipped part, a fallback) goes to the log with
  the run's id as context ([reporting.md](reporting.md)); its `message` counts them ("Colored 8 residues; 2 skipped").
- **Issue codes** are stable strings, namespaced `struct.<area>.<what>` (`struct.data.unknown-format`,
  `struct.session.v5.unknown-kind`), listed in the plugin's spec; a message is for people, a code for programs.
- **What a run reports** (tasks, cancellation, the two code systems, the log): [reporting.md](reporting.md).
- **To the UI**: a result becomes `@molstar/ui`'s `CommandResult` (message, detail, undoable, data) on the manager's
  `outcomes`; a finished action and every failure go to the status line with their actions (`StatusModel.post`:
  Undo, Show the Log, Retry, Load a copy; F-LOG-2); an undo says "Undid <label> · Redo". A failure run from the menu
  also keeps the sentence open with its hint at `field`.

### Running from a host or a test

`plugin.commands` is `@molstar/ui`'s `CommandManager` itself (plugin-context.md; its `describe` as it is), its `run`
typed by the command table, with `group` (packages.md; `group` and the run options' additions are slice 1's first lane,
GATE 1):

```ts
// Typed by the command table: required args where the command has a required field, the result by id, a dry run's
// value (`SceneDiff`, or `ExportPlan` for `export.image`) when `{ dryRun: true }`; an extension's id is untyped.
plugin.commands.run<K extends string, O extends StructRunOptions = StructRunOptions>(id: K, ...rest: RunRest<K, O>): Promise<StructResult<RunResult<K, O>>>;
// Several runs as one history step (below); hooks default to the manager's `groupHooks` (its constructor option,
// `new CommandManager({ groupHooks })`, read at each call: the plugin's checkpoint).
plugin.commands.group<R>(label: string, fn: (scope: { signal: AbortSignal; run: StructCommandManager['run']; group: StructCommandManager['group'] }) => Promise<R>,
  hooks?: CommandGroupHooks, options?: { signal?: AbortSignal; origin?: StructOrigin; scope?: RunScope }): Promise<StructResult<R>>;
// `scope` (an amendment, BEHAVIORS-CODE's review, 2026-11-25): the group's run scope, carried to its runs
// as its origin is; a behavior's group carries the chain's depth in it (composition.md, Behaviors).
interface CommandGroupHooks { begin(label: string, options?: { origin?: string; scope?: object }): void | Promise<void>; commit(): void | Promise<void>; rollback(): void | Promise<void> }
// @molstar/ui's CommandRunOptions: `signal` (the caller's cancellation, reporting.md), `dryRun` (what would change,
// changing nothing: commands with `dryRun`), and the additions, passed to the command as `run`'s fourth argument.
interface CommandRunOptions {
  signal?: AbortSignal; dryRun?: boolean;
  origin?: string;          // who asked; Struct* narrows it to security.md's origins (StructRunOptions)
  gesture?: string;         // runs with the same gesture and `coalesce` key are one step (History)
  scope?: object;           // a host's run scope (Struct*'s `RunScope`: origin, read scope, a chain's depth); a group's runs take the group's
  onProgress?(p: { current: number; max: number; label?: string }): void;   // a long run's progress
}
interface StructRunOptions extends CommandRunOptions { origin?: 'person' | 'host' | 'url' | 'file' | 'link' | 'script' }
```

- **Concurrency** follows the effect (Effects): `view`, `transient` and `read` runs go beside a running commit;
  commits queue.
- **A view that replaces data** (`replacesData`): a snapshot step (`snapshot.apply`, `next`, `previous`) is a `view`
  and `safe` (a step is watched, as v5's are), yet it rebuilds the data tree. It declares `replacesData: true`: the
  effect check skips it, it runs in one engine transaction, and it drops redo; it is no history step, so undo goes to
  the last commit before it. Why not a commit: a show stepped by a link or a person adds no undo steps and stays safe.
- **A dry run** answers "what would this do" with no second command: the Export tab's check (the size, the tiles,
  what the frame holds) is `export.image` run with `dryRun: true` (`Viewer/Export`).
- **Cancel is the signal**: there are no `*.cancel` commands. A task's Cancel (the status column's, a view's own,
  History's task pill) aborts its run's signal; a host aborts its own call's. The result is `aborted`
  ([reporting.md](reporting.md)).
- **A long run is a task**: a command run is one `StructTask` in `models.tasks` ([reporting.md](reporting.md)) whose
  `run` is the run's id (the same id `plugin.events.command` carries), its engine work its children; the command
  reports through its fourth argument's `onProgress({ current, max, label? })` (an export's tiles, a video's frames, a
  fetch's bytes): the manager passes one that updates the run's `progress` (`{ current, max, label? }` on ui's `CommandRun`, read
  in `runs`) and calls the caller's own; the plugin's `models.tasks` reads it (ui has no tasks).
- **A read checked before a press**: a view disables a command whose read the policy would refuse, with the reason,
  through the assets manager's `check(location, origin)` ([security.md](security.md)); the run itself is judged again.
- **`run` checks what the menu checks**: params validated against the definition, every kind (`mapped`,
  `conditioned`, colors, vectors and lists included; an unknown key or a value out of range is `invalid` naming the
  allowed ones, EC-246), `when`, `needs`, the formats, `check`; then runs.
- **`group(label, fn, hooks?, options?)`** runs several commands as one history step, all or nothing (GATE 1, the
  author, 2026-11-25). It takes the lane as one `commit` run titled `label`; `fn` gets `{ signal, run }`, `run` bound
  to the group: its runs pass the group's lane inline, never queued behind it, and take the group's signal and origin
  (`options.origin`) unless they give their own; `scope.group` nests a group the same way. Every inner run, awaited or
  not, settles before the group commits or rolls back. A `group` called with a running lane run's signal
  (`options.signal`) joins that run instead of taking the lane: that is how a lane command (a preset, a loader)
  composes others. `hooks.begin` takes the checkpoint before `fn`, `hooks.commit` makes
  one step of it when `fn` resolves and every inner run succeeded, `hooks.rollback` restores it otherwise: the first
  inner run that fails aborts the group's signal and becomes the group's result. One outcome for the group on
  `outcomes`, none for its inner runs; its `changed` is true when any inner run's was. A group inside a group joins
  the outer one. Why hooks: ui has no history; the
  plugin installs its checkpoint once, when it makes its manager, so a host calls `group(label, fn)`.
- **Any other nested lane run is refused**: a `commit` or `output` run asked for from inside a lane run that is not a
  group is `blocked` ("X cannot run inside Y"), at once, never a wait; a nested call is seen by its signal (the
  scope's, or a running run's), since a page has no async context: a call without one is a host call, and queues; `view`, `transient` and `read` runs from inside
  run beside, as anywhere. Why: a lane run awaiting another waits for itself; presets and loaders that compose commands
  do it inside a group.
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
  An edit command's key is its node and the changed path (`representation.update`, `state.update`: `ref` + `path`),
  so one slider dragged is one step and two sliders are two.
- **Undo is a command** (`history.undo`; `history.go { step }` undoes or redoes to a step): refused with the reason while a run is in flight or a snapshot plays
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

- **On the command**: `shortcut` (one key or a list: the menu's mod+K and shift+mod+P, `camera.back`'s B and alt+←)
  and `scope` (`@molstar/ui`'s keymap and scopes). Scopes here: `global`, `canvas` (the stage has focus),
  `panel:<tab id>`; the nearest scope wins, and one that cannot run never swallows the global one (EC-20).
- **The keys are a behavior**, `core.behavior.keys` ([composition.md](composition.md), Behaviors): triggered by every
  key in the plugin's scopes, it runs the command the keymap gives (the nearest scope's); its params are the table
  (`table`: command id → a key, a list of keys or `null`), what differs from the commands' `shortcut`s. **Three layers**,
  last wins: the command's default (`shortcut`), the host's (a patch of the table in `overrides`, or an `update`;
  `null` removes a key; `undefined` removes the layer's entry, so the layer below shows again: a host's way back),
  the person's remaps (a remap is `behavior.update` of the table, kept in the `keymap` store,
  and the keymap follows; garbage or a throwing store keeps nothing, EC-22). Keys are the plugin's (DOM-free); the
  viewer forwards keydowns to the plugin's key stream. Only the focused viewer reacts (EC-240). A key the behavior did
  not take is a `key` event (events.md).
- **A conflict names the command that runs** (the nearest scope, then the last layer), in Help and at the remap.
- **Help** lists the keys by area and scope with a search over keys and titles; the engine's camera bindings are read
  from the engine, never copied (`Viewer/Help`).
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
| ← / → | `snapshot.previous`, `snapshot.next` (the snapshots feature's) | canvas |
| Space | `snapshot.toggle-play` (the story, or a one-step story's animation; what plays stops) | canvas |
| , / . | `snapshot.frame-back`, `snapshot.frame-forward` (the step's animation a frame) | canvas |
| Escape | the escape ladder (the viewer's): end a tool, then `selection.clear` (with Restore), then `focus.clear`; never the camera | canvas |
| mod+A | `selection.all` | canvas |
| F | `camera.frame` (the selection, else everything) | canvas |
| R | `camera.reset` | canvas |

  The canvas's own bindings (rotate, zoom, clip, picking) are the engine's; commands never override them (F-CANVAS-8).

### In the command menu

- **The menu** is a modal centred over the stage, wherever it is opened from (a button, a key); never anchored to its
  button.
- **Groups and categories**: a group only for three or more commands (`viewerSpec.menu.groupMin`): Load, Select, Show
  as, Color by, Preset, Styles, Measure, Superpose, Camera, Export, View, Snapshots, Sequence; nested where it helps
  (Select › By chain); a category's caption is its area's title ("Representation"). Buttons that open a group
  (Preset, Styles, the selection bar's Show as, the toolbar's Sequence) open the menu inside it; the selection bar's
  Color is the one exception: it opens the Selection panel at its section (`view.show-section`). The preset menu's
  captions are the presets' groups; named selections are rows of the Select group.
- **Sentences** use `fields` hints: `data.load-entry` reads "Load [1cbs] from [PDB]"; `representation.set` "Show
  [selection] as [cartoon]"; `representation.color` "Color [ligand] [orange]"; `selection.set` "Select [A:12-40]",
  with the shared mode as toggles under the head (F-CMD-10).
- **Preview and count** (F-CMD-7): a command with a target previews it (highlight, transient) and counts it ("1
  residue · 20 atoms") through the manager's preview and count ports, after the browse delay
  (`viewerSpec.menu.browseDelayMs`: one delay, the manager's, for every row, presets' previews on hover included).
- **Open where it lives** (F-CMD-6, ⌥↵): a command whose work needs a panel (picking in 3D, several steps: measuring by
  picking, superposing by atoms, the Export tab) has a `view` naming the card or tab and its section; the viewer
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
differs from the defaults) and in the inspector's "Options" fold alike. No separate dialog as the only editor;
only the few commands whose form is long and used often also get a card (⌥↵), editing the same invocation. A command never runs silently at defaults the person did not see. A mapped param switched to another name
keeps what carries over (opacity, color theme) and re-renders in place with the focus on the switch (EC-38, EC-249).

**Edits from a form are commands.** The inspector's form edits `representation.update` (or the node kind's update
command) with the changed path; a slider or a drag coalesces into one undo step at release (`coalesce`, History); a
text field commits on Enter or blur. A form never writes a model or the engine itself, so a custom UI that draws its
own controls runs the same commands (EC-42: an edit in flight is never overwritten by a change from elsewhere).

**A param no editor claims** shows its value read-only and "Open where it lives" when a node or command edits it
elsewhere, never "unsupported" (EC-248). Deep nesting: a fold nests two levels inline; past two a group opens as its
own page within the fold, with a back row (EC-251). "Show all" stays open after a search.

## Defaults

The command menu, its sentence, the Options fold and Help are `@molstar/ui`'s, unchanged: a modal centred over the
stage (the canvas stays live for previews), 24 px rows, the sentence as tokens a row tall, the fold closed
(`viewerSpec.menu.optionsOpen`). What
Struct\* draws is its own forms (the type grid, the theme list with painted previews, the canvas sections) and the
field editors (swatches, targets).

**Mock**: `Struct*/Viewer/Design/Viewer/Command menu` — the menu browsing (empty, a group, a search), a sentence with a target
(a query explained, a not-found), "Show as" with its tile grid, "Color by" with painted themes, a non-flat command in
the Options fold (a mapped union and an object list), "Color by" with an extension's theme and its own editor, a
param no editor claims, a blocked row with its reason, a failure kept open. Fake data, the
real `@molstar/ui` menu. **Precedent**: editor command palettes.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `core.behavior.keys` | on; `table`: none (the commands' `shortcut`s) | the host's layer and the person's remaps over the defaults, one `update` each | a host's table (`update`, or a patch in `overrides`); a key `null`; off (no keys) |
| `config.history.limit`, `config.history.maxCheckpointBytes` | plugin-context.md's | one owner | — |
| `config.targets.languages` and the default language | [selection.md](selection.md)'s | target fields read queries in these | — |
| `viewerSpec.menu.browseDelayMs` | 80 ms (`@molstar/ui`) | preview where the highlight rests | any |
| `viewerSpec.menu.optionsOpen` | folded (closed) | the sentence first; the form on demand | open |
| `viewerSpec.menu.placement` | `centred` (a modal) | a menu anchored to its button ends up too small | `anchored` (under its button, locked to its group) |
| `viewerSpec.menu.groupMin` | 3 commands | a group of one or two is a detour | any number; 0 (every area a group) |
| `config.targets.ambiguous` | `ask` (a row per structure in the completion; at run time `invalid` on `target`, naming them) | a target meant for one structure never silently changes two | `all` (every structure it resolves in) |
| `config.security.linkCommands` ([security.md](security.md); the `safe` flag on each definition) | `camera.*`, `focus.set`, `focus.clear`, `snapshot.apply`, `selection.set`, `highlight.*` | a description's link must not destroy (view and read only) | narrower |

## Rejected alternatives

- **Operations under commands** (an API of operations, commands generated from them): two names for one thing, two
  places for flags; the typed helpers give hosts the typed surface without a second layer.
- **Commands with views in the plugin**: the plugin must run in Node and a custom UI must not inherit our views.
- **Toggle commands**: not idempotent; a script or a link run twice undoes itself.
- **Throwing on failure**: a host would wrap every call; the result says why, with a code.
- **Concurrency per command** (each command's `when` refusing while a run is in flight): every command would repeat
  the same rule; the effect already says what a run may touch.
- **A plan command beside the run** (`export.plan`): two commands to keep in step; `dryRun` on the same one.
- **`*.cancel` commands**: a cancel needs to name the run; the run's own signal already does.

## Consequences

- The viewer registers command forms and field editors from its spec; an extension's viewer part adds its own.
- **`@molstar/ui` additions** (decided per row in [packages.md](packages.md)):
  1. `CommandManager.run(id, args, options: CommandRunOptions)` (`signal`, `dryRun`): run a command with given args without an invocation, with
     the same checks (`when`, the formats, `check`), returning its outcome; today a command with params only runs
     through `open` and an invocation. Before slice 1.
  2. Concurrency by effect: `view`, `transient` and `read` runs beside a running commit (today one run at a time
     blocks the rest); commits queue. Before slice 1.
  3. The editor registry (by command, provider, field format, param type) read by every form, and the row for a param
     no editor claims; slice 1. The form already draws every type, nested.
  4. Several keys per command, the menu's group minimum and placement, a failed run's hint and `field`, per-choice
     `when`: with the slices that draw them (packages.md's table).
  5. `CommandManager.group(label, fn, hooks?, options?)` with the nested-run rule; `changed` on `CommandResult`;
     `origin`, `gesture` and `onProgress` on `CommandRunOptions`, passed to a command as `run`'s fourth argument;
     `when` and `check` returning `{ message, code, data? }` as the outcome's `detail`: slice 1's first lane, before
     presets and loaders compose commands (GATE 1).
- The generated typed helpers come from the typed command map (`StructCommandTable`, above; a feature's own by
  `defineCommands` returning a typed record): `plugin.api.<area>.<camelCase verb>` is a mapped type, no build step.
- Every feature's commands are tested headless: params validated, `when`, results, the effect checked against what
  changed, undo of each `commit` command (a conformance suite over the registry).
- Edge cases covered: EC-1…13, EC-20…23, EC-130…134, EC-240, EC-242, EC-244, EC-246, EC-248…251.

## Tensions

- **Settings and the document**: `settings.set` is preferences only and never undone; what changes the scene is not a
  setting but the scene's look (`canvas.set`, Component options), a commit. A setting that turns out to change the
  scene moves to a commit command, never becomes an undoable `settings.set`.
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
| One definition, effects, the runner's checks | plugin/commands › Commands |
| Ids and areas | plugin/commands › Commands › Ids |
| Results, error and issue codes | plugin/commands › Commands › Results |
| Targets and the target reader | plugin/commands › Targets |
| History steps, groups, gestures | plugin/commands › History |
| Keys and their layers | plugin › Keys |
| Command forms and field editors | viewer › Command forms |
| One editor registry (command, provider, format, type); edits from forms are commands | viewer › Parameter UI |
| The complete params form, one control per param type | ui (`@molstar/ui` forms spec) › Params form |
