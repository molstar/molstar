# Plugin context: a headless `StructPlugin` over the Mol\* plugin engine, wrapped whole and used narrowly

## Intent

A host gets one object, `StructPlugin`, that loads structures, volumes, MolViewSpec and SeqViewSpec files, holds the
scene, the selection, the camera, the snapshots and the session, and does everything through commands, in a browser or
in Node, with or without a canvas. The default UI (`@molstar/struct-viewer`) and any custom UI are views over its models
and commands, nothing more.

For now the plugin wraps the Mol\* plugin engine (`PluginContext` of `@molstar/plugin`) whole: its state tree,
transforms, builders, presets, format registry, Canvas3D wiring and the MolViewSpec runtime work as they are, which is
most of what parity takes and none of it UX (the author, 2026-11-24: "for now, we wrap the basic plugincontext as a
whole, but ignore most of its functinality"). The plugin's own work is what is new: reactive models, commands, the
session, and the seams a UI binds to.

This is the plugin's design (headless); the UI's is `views.md`, the spec's `composition.md`, the commands' `commands.md`.

## Precedents

- The Mol\* plugin engine: taken, the state tree, transforms, builders and presets, formats, representation and theme
  registries, custom properties, Canvas3D and its context, the animation loop, the asset manager, the headless context
  pattern (a context whose canvas comes from an offscreen renderer). Not taken: its public surface (a god object of
  public fields), rxjs subjects as the API, immutable.js manager state, its command dispatch, layout, toasts, task
  overlay and React type leaks.
- Seq\* (`createSeqViewer`): taken, a spec composes the instance, no target means headless, models on
  `@molstar/core/reactive`, commands registered into the host's `CommandManager`, `settle()`, ports passed in
  (assets, clock), one history stack through participants. Departs: Seq\* owns its engine; this plugin wraps one.
- `@molstar/ui`'s models (`CommandManager`, `HistoryModel`, `StatusModel`, `LogModel`, `ShellModel`): taken as the
  plugin's own command, history, status and log machinery, DOM-free.

## Decision

### The object

```ts
interface StructPlugin {
  readonly spec: StructPluginSpec;
  readonly commands: CommandManager<StructCommandContext>; // @molstar/ui; every action is a command
  readonly api: StructApi;                                  // typed helpers that run the same commands
  readonly models: StructModels;                            // reactive, read-only from outside
  readonly events: StructEvents;                           // what happened ([events.md](events.md)); models are what is
  readonly targets: TargetReader;                          // read text into a `Target`, resolve, print ([selection.md](selection.md))
  readonly behaviors: StructBehaviors;                     // what it does on its own: list, register, update, off ([composition.md](composition.md), Behaviors)
  on<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void, filter?: EventFilter): () => void;
  readonly issues: ReadonlyState<readonly StructIssue[]>;   // what composition and loading reported
  settle(options?: SettleOptions): Promise<SettleResult>;  // all pending work done (Settle lists the sources)
  runTask<T>(task: Task<T>, options?: RunTaskOptions): Promise<T>;                       // a @molstar/core Task, as a task
  runTask<T>(label: string, work: (ctx: TaskContext) => Promise<T>, options?: RunTaskOptions): Promise<T>;  // async work, as a task
  readonly views: ReadonlyState<readonly StructView[]>;     // the attached views; one in v6 (Views, below)
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;   // a view on the host's canvas, or offscreen
  detachCanvas(view?: StructView | string): void;          // the view, else every view; the scene stays
  dispose(): void;
}
```

`plugin.engine` exists on the implementation and is not on the public type. Nothing public returns or accepts a
`PluginContext`, a `StateObjectCell`, an rxjs observable or an immutable.js collection. `plugin.commands` is
`@molstar/ui`'s `CommandManager` itself (with the `run` and concurrency additions, and slice 1's `group`, `changed`
and run options, [packages.md](packages.md)), not a wrapper; `plugin.api` is generated from the same definitions. `StructEventKind` is every key of `StructEvents` but
`ext` (extensions' events are read from `plugin.events.ext[id]`).

### The models

One set, each a reactive model (`@molstar/core/reactive`), read-only from outside, owned by one draft:

| Model | Shape (one line) | Owner |
|---|---|---|
| `scene` | the scene's nodes keyed by ref: structures, components, representations, volumes, shapes, particles, measurements, extension rows; lazy groups and facts; a group's pending state, a row's fetch state (idle, fetching, failed) and `opens` (the view or async command its Open runs: fetch, then open, the row busy until it settles); `SceneNode.label` stored plain, any suffix ("· 2 chains") display only | [scene-model.md](scene-model.md) |
| `cells` | the engine's state tree read-only, a cell per ref (transformer, params, status, error, `cell:collapsed`), for the state tree page | session.md, this draft (Guardrail 2) |
| `properties` | custom properties per structure: status (off, computing, on, failed), `ensure`, cancel | scene-model.md |
| `selection` | the live selection (a bundle per structure, the order of additions, `asTarget()`), `mode` (interact, select), `lastPicked` (Shift+click's start), its bounded history (`config.selection.historySize`, 10), `named` | [selection.md](selection.md) (`SelectionModel`) |
| `focus` | the focused target or none, a short history | selection.md |
| `hover` | the current hover per surface and view, and `current` | [interaction.md](interaction.md), [events.md](events.md) |
| `drag`, `input` | the drag in progress or none; the modifiers and buttons held | events.md |
| `highlight` | the highlight channels' current targets (a plugin concept; one 3D mark in v6) and the marks per owner, each with its tone | interaction.md |
| `camera` | the camera per view (`camera.view(id)`), mirroring Canvas3D's; its history for `camera.back` (20) | [canvas.md](canvas.md) |
| `looks` | per view the canvas look; the data palette; style layers per structure | canvas.md, [themes.md](themes.md) |
| `export` | view state, never saved: the request being edited (an `ImageRequest`; the output, Image or Animation, with the animation's settings), its resolution (the dry run), the preview's state (`idle`, `rendering`, `settled`, `stale`), the queue: the running export with its progress and the waiting ones | [canvas.md](canvas.md), The export model |
| `presets` | the catalog by kind, `applies` per structure, `build`; the saved presets; the preset last applied per structure; each preset's icon or thumbnail | [presets.md](presets.md) |
| `themes` | the composed color themes (`ThemeInfo`), what applies per target, painted previews (`preview(structure, theme)`) | [themes.md](themes.md) |
| `registries` | representation and volume-representation providers for forms and pickers | themes.md |
| `formats` | the readable formats, with lazy extensions' stubs | [formats.md](formats.md) |
| `loadActions` | the load-action registry: each entry a command (`data.load-*`, an extension's import, `data.run-action`) with a title, a one-line description, an order and a `when`; built-ins first, then extensions in composition order | formats.md |
| `annotations` | the annotation offer: per structure loaded by a person, an annotation beyond the built-ins, offered once (Show runs `annotation.apply`, Dismiss), never saved | formats.md |
| `snapshots` | the story's steps, the current step, playing, the last removal (Restore step) | [session.md](session.md) |
| `audio` | the one audio player of descriptions: source, playing, position, duration | [markdown.md](markdown.md) |
| `session` | the current session as data, absent while nothing is loaded: its title, file, dirty flag, last open's issues, the counts (structures, atoms, volumes) and Home's line ("1CBS · 3,624 atoms") | session.md, formats.md |
| `history` | undo and redo (`@molstar/ui`'s `HistoryModel`); each step's label, target and change (F-HIST-3) | this draft, Commands and undo |
| `tasks` | running tasks (`StructTask`), nested by `parent`, with `progress`, `cancellable` and `run` (the command run they belong to) | [reporting.md](reporting.md) |
| `log` | one bounded log (`@molstar/ui`'s `LogModel`) | reporting.md |
| `settings` | the composition's settings and the device preferences | [composition.md](composition.md), canvas.md |
| `behaviors` | the registered behaviors in order (`BehaviorInfo`: id, label, owner, triggers, on/off, params and defaults, `on`, `off` or `failed`, the last run's outcome) | composition.md, Behaviors |
| `measurements`, `trajectory`, `animation` | rows and players over engine cells | features, canvas.md |
| `volumes` | volumes and their representations over engine cells; each map's statistics (min, max, mean, sigma) and histogram | scene-model.md, views.md |
| `particles` | particle lists over engine cells: each list's facts (count, format, orientations, fibers, attributes with their ranges, the cell), its targets with their source and state, its representations, its frame and playing state, and for a list read by tiles what is in view, loaded and drawn | scene-model.md, views.md |
| `busy` | any commit or task in flight | reporting.md |

An extension's models join under its id (`plugin.models.ext['anvil']`). What is the viewer's alone is not a plugin
model: a stage pane's place (the panel's or floating) and its floating box, the snapshot list's view (compact or
expanded), folds and widths are kept in the viewer's `layout` store ([persistence.md](persistence.md)).

### Guardrail 1: the engine is private

- The engine is constructed, owned and disposed by the plugin. Models, commands and the API read and write it; their
  signatures use the plugin's own types (refs as strings, `repr` nodes, the serializable `Target`); models hold
  targets, never `Loci`: a `Loci` is made only by a `loci()` entry and inside the hover path
  ([selection.md](selection.md)).
- An extension reaches the engine in two ways only ([composition.md](composition.md), An extension): declaratively,
  `engine: { registry, behaviors, config }` (registry entries the plugin registers and unregisters for it), and, for
  what has no declarative form, one hook, `StructExtension.engineHook?(ctx: StructEngineContext)`, given the engine and
  a registrar whose registrations are undone when the extension is unloaded (MolViewSpec extensions, format providers
  with custom wiring). Everything an
  extension wants the user to do is still a command of the plugin.
- A host never gets the engine. A host that needs a Mol\* plugin engine API asks for a command or a model; a missing
  one is a gap, filed against the plugin.

### Guardrail 2: one owner per concern

Each concern has one owner of its truth. "Model" is a reactive model of the plugin; "engine via adapter" means the
engine's manager holds it and a plugin model mirrors it read-only; "engine, used directly" means the plugin calls it
with no model of its own; "not used" means nothing of the plugin calls it and no view shows it.

| Concern | Owner | Why |
|---|---|---|
| State tree (data) | engine, used directly: **the truth for `data`** (review 1, A1); `models.scene` derives from it; serialized at save, built at open ([session.md](session.md)) | the reconciler, cells, transforms and versions are the library; the engine writes this tree by itself too |
| State tree (engine behaviors) | engine, used directly, behind `models.settings` | the engine's behaviors stay where custom properties and representations expect them; they are not the plugin's behaviors (below) |
| Builders | engine, used directly | the state builder is how cells are made |
| Presets (hierarchy, representation) | new model (`plugin.models.presets`: registry, apply in one engine transaction with a checkpoint) over wrapped engine presets until ported ([presets.md](presets.md)) | a preset undone in one step and recorded in the session; pure presets preview, wrapped ones apply for real |
| Formats, format registry | engine, used directly; `models.formats` lists them | the registry already dispatches by extension and content |
| Transforms | engine, used directly | the session's data level is these cells (`session.md`) |
| Canvas3D and its context | engine, used directly, behind a `StructView` created by `attachCanvas` | one renderer in v6; the plugin's API is plural so more views need no break (Views) |
| Representation and theme registries | engine, used directly; `models.registries` lists them for forms and pickers | registered by the spec's entries |
| Custom properties | engine providers; the lifecycle (on demand, status per structure, cancellation) is a model (`models.properties`, [scene-model.md](scene-model.md)) | consumers attach what they need; the session keeps which are on |
| Structure hierarchy | model (`models.scene`), derived per changed node from the tree, with a kind registry ([scene-model.md](scene-model.md)) | the scene panel's rows, with the plugin's own grouping and lazy contents; the engine's hierarchy is not read |
| Component manager | model (`models.scene` options) and commands; engine builders do the work | scene options (hydrogens, quality, material) are session state the plugin owns |
| Selection | model (`models.selection`: the live selection as view state, its additions and bounded history, named selections as committed targets; [selection.md](selection.md)), written **through the engine's selection manager** (an adapter) | the engine's select behavior re-applies marks from that manager on every representation rebuild, so marks written around it are lost; no groups: named selections are the saved form |
| Focus | model (`models.focus`), written **through the engine's focus manager** (an adapter), which drives the focus representation and the camera | transient: one focus and a short history, never saved ([selection.md](selection.md), Focus) |
| Hover, highlight | model (`models.hover`, `models.highlight`) fed by an adapter over the engine's interactivity; the channels are a plugin concept: in 3D they share the engine's one highlight mark and color in v6 (priority picks the target), on 2D surfaces each has its color ([interaction.md](interaction.md)) | transient; the hover label and Seq\*'s link read the model |
| Interactivity (picking, granularity, click owners) | engine via adapter | the canvas events are the engine's; the model sets granularity and owners |
| Camera | model (`models.camera`), keyed by view id: commands write it into Canvas3D; during the person's gestures and Canvas3D's transitions, Canvas3D owns the camera and the model mirrors it | a session level; snapshots and transitions read it |
| Snapshots | engine via adapter, **provisional** | the MolViewSpec runtime writes the engine's snapshot list; `models.snapshots` mirrors it until MolViewSpec has a port (`session.md`, MolViewSpec) |
| Measurements | model (`models.measurements`) over engine cells | the measurements are tree cells; the model lists and labels them |
| Volume manager | model (`models.volumes`) over engine cells | iso levels, channels and streaming as rows |
| Particle hierarchy manager | model (`models.particles`) over engine cells | lists, targets, representations, frames and tiles as rows; built only with the particles feature |
| Animation (built-in animations, the loop) | engine's registry and loop, behind `models.animation`; time from the clock port ([canvas.md](canvas.md)) | tests and video step frames deterministically |
| Trajectory frames | model (`models.trajectory`) over engine cells | the player's state |
| Layout | not used | the UI's (`@molstar/ui` shell) |
| Toasts, task overlay | not used; `models.tasks` and `models.log` bridge the engine's task and log events | `@molstar/ui`'s `StatusModel` and `LogModel` show them |
| Log | model (`models.log`, a `LogModel`) fed by the engine's log | one log for plugin and engine |
| Commands | model (`plugin.commands`, `@molstar/ui`'s `CommandManager`); engine commands called inside handlers only | one command surface |
| Behaviors (what the plugin does on its own) | model (`models.behaviors`) and the `behavior.*` commands; each effect a command ([composition.md](composition.md), Behaviors) | one list a host reads, switches and replaces by id; one path for every change |
| Engine behaviors (camera controls, snapshot keys, loci highlight) | the engine's static built-ins (always on: state, representation, camera, misc) and the dynamic ones the features list; key bindings are the plugin's keys behavior (`core.behavior.keys`) | keys go through one keymap |
| Drag and drop | model (the plugin's open dispatch, `formats.md`); engine handlers called for formats that register one | one drop path |
| Settings | model (`models.settings`): canvas, renderer, interactivity, scene options, the engine behaviors' params, the plugin behaviors' on/off and params (preferences) | one settings model the Settings view and the session read |
| Undo history | model (`models.history`, `@molstar/ui`'s `HistoryModel`) | a checkpoint is the engine's state-tree snapshot plus revisions of the plugin's levels (Commands and undo) |
| Markdown extensions | engine's parsers and ref and URI resolvers, used directly; its `tryExecute` and audio element not used: links run commands through the plugin's link table, audio is `models.audio` ([markdown.md](markdown.md)) | MolViewSpec stories use them; the `link` origin and `safe` rule must hold |

### Guardrail 3: a minimal engine spec

- The plugin composes the engine's `PluginSpec` from its own spec: the registry entries its features and extensions
  bring, and only the dynamic behaviors they need, each listed with the feature that needs it. The engine's static
  built-in behaviors (state, representation, camera, misc) and its interactivity and label managers are always made by
  its `init()`; they are on in every composition.
- The engine's managers are constructed with it (they are fields of the engine, not optional); "ignored" means no
  plugin code calls them and no view shows them. Their cost, measured in slice 0: skipping layout, toast, the
  hierarchies, component and measurement managers saves about 0.4 ms, 0.1 MB and 17 subscriptions; no engine change
  (GATE 1, the author, 2026-11-25).
- **Measured in slice 0** (the spike): a bare engine's startup and heap, the baseline. The budgets (Performance) are
  fixed numbers, set at GATE 1; each fallback's trigger is a separate threshold on the same measurement, so a budget
  never moves to the measurement that would fire the fallback. Why two numbers: the budget bounds what Struct\* adds;
  the trigger says when to act on the engine itself (lazy GPU backends, the canvas split) instead of squeezing the
  plugin.

### Guardrail 4: one bridge file is the only rxjs

- Review 1, A2 (the author, 2026-11-24): the engine moves from rxjs to `@molstar/core/reactive` **after the viewer
  being replaced and its packages are deleted**, in a lane of its own ([events.md](events.md), The engine and rxjs).
  Until then the engine stays on rxjs, and one module of the plugin, the engine bridge, is the only code in Struct\*
  that imports rxjs: it subscribes to the engine's streams and writes the plugin's models and `plugin.events`. A lint
  rule bans `rxjs` everywhere else in `packages/struct/*`.
- A bridge unsubscribes on dispose; a test counts live subscriptions after dispose (zero).
- Engine events that fire during a state update are coalesced to one model write per update.
- What the plugin gives the engine goes through the bridge or a port, never a patch: the canvas's click slop
  (`config.interaction.clickSlopPx`, set on the attached canvas's input observer, so canvas clicks and forwarded
  gestures agree; slice-2 ENGINE2), and the camera volume streaming reads (the camera model, given to the engine's
  streaming behavior; streaming needs no canvas).

### Guardrail 5: the replacement list

Each engine part the plugin leans on, with what would replace it and the trigger.

| Engine part | Replacement | Trigger |
|---|---|---|
| Snapshot manager | `models.snapshots` as the owner, steps as session patches | MolViewSpec's runtime takes a sink port for its cells and steps |
| The engine's tree as the truth for `data` | the session tree as the truth, commits as repr patches, the engine as its runtime | the engine's tree gains positional insert and reorder, the engine stops writing the data tree outside commands (focus representation, streaming, managers), and checkpoints of the engine's tree cost past `config.history.maxCheckpointBytes` |
| The rxjs bridge | none: the engine's streams are `@molstar/core/reactive`'s | the viewer being replaced and its packages deleted (events.md) |
| Interactivity, loci labels | the plugin's picking adapter over Canvas3D | a hover or picking change the engine's managers cannot take, or the hover hot path's allocation bound failing |
| Structure selection and focus managers | the plugin's models writing marks and the focus representation themselves | the engine's select and focus behaviors replaced (they re-apply marks from the managers) |
| Engine behaviors for keys (camera controls, snapshot controls) | the plugin's keys behavior (`core.behavior.keys`) running commands | slice 1, if the engine behaviors' bindings conflict with the keymap |
| Reads that bypass the asset manager (listed in [security.md](security.md), The asset policy) | each read through the asset manager's `resolve`, under the policy | the lane that wraps the feature or extension making the read |
| Builders and presets | kept | a session or command need they cannot meet |
| The engine as a whole | a context implementing only what transforms and MolViewSpec read (registries, assets, bond providers, substructure parent, log, task runner) | a fallback trigger of Performance fired and the engine-side fixes (lazy GPU backends, the canvas split) not enough, or the engine's managers getting in the way of a model |

### Lifetime

- `createStructPlugin(spec, options?)` composes the engine spec, constructs the engine, runs its `init()`, registers
  the spec's features and extensions in order (all or nothing: a failed registration undoes the earlier ones and
  rejects with a coded error), builds the models and commands, and resolves. No canvas until `attachCanvas`.
- `attachCanvas(host, { id })` creates a view: Canvas3D on the host's canvas (the browser) or an offscreen renderer
  (Node, through the headless port), and returns its `StructView`. `detachCanvas(view)` removes it and keeps the
  scene. The session never depends on a canvas having existed.
- **An engine change** (review 1, A3): the engine sets its canvas once and adds a representation to it only when the
  representation's object is created, so representations built before a canvas exists are never drawn. The engine
  gains attaching a canvas after load (adding the existing representations) and detaching it; a lane of slice 1.
  **Until it lands**, `attachCanvas` is only valid before the first load (`struct.view.attach-after-load` otherwise),
  and the default viewer attaches before it loads anything.

### Views

The author (2026-11-24): the plugin's API supports several canvases out of the box, one used for now; a scene per
view "changes the data model a lot, and perhaps should wait till 7.0". So the API is plural and the capability is one.

```ts
interface StructView {
  readonly id: string;                         // 'main' for the first unless given
  readonly camera: ViewCamera;                 // also plugin.models.camera.view(id)
  readonly canvas: ReadonlyState<CanvasLook>;       // the view's look (in the session); device settings are models.settings ([canvas.md](canvas.md))
  readonly size: ReadonlyState<[w: number, h: number]>;
  pick(x: number, y: number): Target | undefined;
  image(request?: ImageRequest): Promise<Blob | Uint8Array>;   // canvas.md, The image path
  dispose(): void;
}
```

- **Plural now, at no cost**: views are a collection with ids; the camera model, the canvas settings, pointer events
  (`viewId`, [events.md](events.md)), the session's `view` level (cameras by view id, [session.md](session.md)) and
  the camera commands (an optional `view`, default the focused or only one, [commands.md](commands.md)) are keyed by
  view. A one-view plugin reads exactly as before: `'main'` is implied everywhere.
- **One view in v6**: attaching a second while one is attached fails with `struct.view.unsupported`
  (`config.views.max`, 1), and attaching after a detach makes a new `'main'`. Why: the engine has one Canvas3D, and
  Canvas3D owns the representations' GPU objects; a second view is engine work.
- **Later, without a break**: (v6.x, recommended next) several viewports of one scene in one graphics context (two
  cameras, one set of GPU objects drawn twice: split views, a picture-in-picture, a fixed overview); (v7) a scene per
  view (per-view visibility and representations, a second context duplicating or sharing geometry), the data-model
  change, designed then.
- **The scene is shared**: every view draws the one scene; visibility, representations and the selection are the
  plugin's, never a view's (until v7). Per-view state is the camera, the canvas settings and the size.
- `dispose()` disposes in reverse order: views first (the viewer's own dispose), then commands, models and bridges,
  then the engine, then the ports the plugin created (not the ones given). A disposed plugin rejects commands with
  `struct.plugin.disposed`.
- **Two plugins on a page**: each plugin has its own engine, keymap, asset manager (unless the host passes a shared
  one), history and storage namespace (`options.persistKey`). Known process-wide state, listed and tested with two
  plugins: the engine's transformer registry (shared, registration idempotent), the saccharide component map type set
  by the engine's constructor (the same value from every plugin, or a conflict reported), `ReactiveConfig.onUnhandledError`
  (not used for the plugin's errors: they go to each plugin's log). Keys reach the plugin whose UI has focus; scoping
  keys to a DOM subtree is the viewer's (`@molstar/struct-viewer`), not the plugin's.

### Ports

Passed in `options` (§compose-through-ports). **The plugin's defaults are Node-safe**: the plugin imports nothing of
the DOM, so its defaults work in Node and in a browser alike; the DOM defaults are `@molstar/struct-viewer`'s
(`domPorts()`), and the app passes them (review 1, headless defaults).

| Port | What | The plugin's default | The viewer's and the app's (`domPorts()`) |
|---|---|---|---|
| `options.assets` | fetch, files, archives; held bytes for saving; wrapped by the read policy, whose `check(location, origin)` answers before a press without reading ([security.md](security.md)); one manager for the engine, the plugin, Seq\*'s data store and the session ([composition.md](composition.md), Ports and options) | a new `DefaultAssetManager` (global `fetch`), wrapped by the read policy ([security.md](security.md)), disposed with the plugin | the same; tests a fixture manager |
| `options.storage` | settings, keymap, layout, saved presets and sessions, the light restore ([persistence.md](persistence.md)) | in memory for the run | the app's `browserStorage()` (IndexedDB, a `localStorage` mirror for the theme), keys under `options.persistKey` |
| `options.clock` | time and frames (`now`, `requestFrame`) | a manual clock (`ManualClock`, with `step(ms)`; a test makes one with `manualClock()` from `@molstar/struct-plugin/testing`): `now` from `performance.now()`, frames when stepped or when a view asks | the DOM host's animation frames |
| `options.canvas` | the factory of the canvas host the viewer (or a host's own code) passes to `attachCanvas`; `attachCanvas(host)` always takes the host itself, so a host never needs the option | none (headless); `headlessCanvasHost()` (the `gl` renderer) on request | the DOM canvas the viewer mounts (`domCanvasHost(element)`) |
| `options.files` | saving a file | returns the bytes (`{ name, bytes }`) | an anchor download |
| `options.media` | the one audio player of descriptions (`StructMediaPort`: `open({ name, bytes, type? })` → `{ play, pause, seek?, onState(time, duration, ended, error), dispose }`); the plugin reads the bytes through the policy and hands them over ([markdown.md](markdown.md)) | none: `audio.*` is `struct.audio.unsupported` (EC-366) | an `HTMLAudioElement` on a Blob URL of the bytes |

The engine's animation loop reads the global clock and Canvas3D's frame request; the clock port drives it through the
loop's `tick` until the engine takes a clock (canvas.md).

### Errors

- Coded errors (`CodedError`), codes namespaced `struct.<area>.<what>` (`struct.load.unknown-format`,
  `struct.session.v5.unknown-transformer`, `struct.plugin.disposed`), cataloged per area in the plugin's `_spec`
  (§cataloged-codes). Engine errors are caught at the bridge and wrapped with a code and the engine message as
  detail.
- Cancellation is the `aborted` result class, never a failure and never logged as an error (§cancellation-codes;
  [reporting.md](reporting.md)).

### Settle

`plugin.settle()` resolves when every source of pending work is idle. The engine has no single quiescence signal, so the
plugin lists the sources it waits on, each with a test: the plugin's commands in flight; the engine's state updates
(`isUpdating`) and its task manager; lazy parts loading; the bridges' pending writes; custom-property computations
(`models.properties`); the focus representation's and volume streaming's pending updates (counters added where the
engine has none); scheduled immediates the engine queued; derived models not yet computed; and, with `frames`, frames
asked for and pending GPU work. Tests wait on it, never on a fixed step.

Checked one by one in slice 0's spike: the engine signals only its state updates (`isUpdating`) and animations
(`isAnimating`). The rest need a counter, each an engine change of slice 1 (Consequences):

| Source | What the engine gives today | The counter |
|---|---|---|
| the task manager | no public count | a public count of tasks running |
| the engine's commands | `dispatch` with no pending count | in flight between `dispatch` and its resolve |
| the focus representation | its updates run unobserved | its pending updates |
| volume streaming | its reads and rebuilds run unobserved | its pending reads and updates |
| scheduled immediates and timers | queued with no record | queued and not yet run |
| a frame | "draw requested" not readable | a frame asked for and not yet drawn (with `frames`) |

The plugin's derived models need none: they compute on read. Settle is parametrized per call:

```ts
interface SettleOptions {
  timeoutMs?: number;        // default: `config.settle.timeoutMs` (30 000); `Infinity` waits for ever
  signal?: AbortSignal;      // the caller's cancellation; settle rejects with `aborted`
  frames?: boolean;          // wait for frames the plugin asked for too (default `config.settle.frames`)
  onTimeout?: 'reject' | 'resolve';   // default 'reject' with `struct.plugin.settle-timeout`; 'resolve' returns
                                      // the pending work instead, for a caller that only wants to know
}
interface SettleResult { settled: boolean; pending: readonly PendingWork[] }   // what was still running, by kind and label
```

A frame is not waited for while the clock is paused (a hidden page draws none): settle resolves without it and reports `struct.plugin.clock-paused` once per pause.

A timeout names what is still pending (a task's label, a lazy part, an engine update, an engine command by name, a scheduled timer).

### Commands and undo

Described once here; [commands.md](commands.md) and the other drafts refer to it.

- **A commit is one engine transaction with a checkpoint.** A command whose effect is `commit` takes a checkpoint (the
  engine's state-tree snapshot for `data` and the revisions of the plugin's own levels), runs its builder updates as
  one engine transaction, and on failure or `aborted` restores the checkpoint, so no half-applied change remains. One
  run is one undo step labelled by the command.
- **A dry run** (`plugin.commands.run(id, args, { dryRun: true })`) is offered by commands whose effect can be computed
  without the engine (pure presets, the plugin's own levels, an export's plan): it returns what would change (nodes
  added, removed, changed; for `export.image` the size, the tiles, what the frame holds) and changes nothing.
- **Previews and drags are overlays, not engine edits.** A hovered preset (pure ones only), a theme previewed in the
  picker, a slider being dragged: the plugin shows them through transient overlays (highlight, a preview
  representation, a param override applied at release) with a cost bound (`config.preview.maxAtoms`); past it, no
  preview, only the result on release. A drag coalesces to one commit at release.
- **Concurrency is derived from the effect**, never from each command's `when`: `view`, `transient` and `read`
  commands run while a `commit` runs (a click, a camera move, a selection during a load); commits and outputs queue;
  undo and redo are refused while a commit is in flight ([commands.md](commands.md), Effects; `@molstar/ui`'s
  `CommandManager` additions, packages.md).
- **Every run takes an `AbortSignal`**; aborting it before the effect lands restores the checkpoint and returns
  `aborted`.
- **A group is one checkpoint** (GATE 1, G1-5): `plugin.commands.group(label, fn)` is `@molstar/ui`'s `group` with the
  plugin's checkpoint as its hooks, installed when the plugin makes its manager: `begin` takes the checkpoint, `commit`
  makes it one undo step labelled `label`, `rollback` restores it. Runs inside it pass its lane; any other lane run
  started inside a lane run is refused (`blocked`), never awaited; a lane command composes others through a `group`
  given its own signal, which joins its run ([commands.md](commands.md), Running from a host).
- **What a run returns and knows** (GATE 1, G1-6): `@molstar/ui`'s `RunOutcome<R>`, `value` the command's typed
  result, `result.changed` whether it changed anything (no step when false); the command gets `origin` (the `safe`
  check for links, the read policy), `gesture` (coalescing a drag) and `onProgress` as `run`'s fourth argument.
  Confirming a destructive run is the command's own step (its args' `confirm`), not a run option.

**Undo scope**, the one table:

| What changes | Undone | Why |
|---|---|---|
| a `commit` command (data, scene options, looks, layers, named selections, Seq\* edits, presets) | yes, one step each | the document |
| opening a session, clearing the scene | yes, one step (undo restores the scene before it) | an open that replaced work by mistake is recoverable |
| the snapshot list's edits (add, retake, reorder, remove, describe) | no; the list keeps its own last removal ("Restore step") | viewing and authoring the story is not editing the scene |
| applying a snapshot step, playback | no | viewing |
| the camera | no; a camera history (`camera.back`, 20 entries) | looking around never costs a step |
| the live selection | no; a bounded selection history (10 entries) and Restore in the status line ([selection.md](selection.md)) | review 1, A5 |
| retrying a failed cell (`state.update { force: true }`) | no step; a failed load leaves a failed cell | a retry repeats what the step already holds |
| focus | no; a short focus history | transient |
| settings: the look of a view (in the session) | yes | the document |
| settings: device preferences, layout, keymap | no | preferences |

Bounded by `config.history.limit` (steps) and `config.history.maxCheckpointBytes` (the oldest dropped first, said once).

### Performance

From the principles (§performance-tested, §zero-alloc-hot-loops). Budgets are fixed numbers (GATE 1, the author,
2026-11-25), each with its lane and fixture; a budget fails the build. A fallback trigger is a separate threshold on the
bare engine's own measurement (Guardrail 3): crossing it opens engine work, it fails nothing.

| Representative | Budget | Lane | Fixture |
|---|---|---|---|
| startup, the cold process (module evaluation and `createStructPlugin` resolved, default spec, Node) | ≤ 1.5× the bare engine's, and ≤ 400 ms | medium (bound in `itWithin`, heavy) | none |
| heap after startup (default spec) | ≤ bare engine + 15 MB | heavy (heap guard) | none |
| bundle: `@molstar/struct-plugin` minimal / default, gzipped | ≤ +140 kB / ≤ +350 kB over the engine (minimal raised from +120 kB in slice-1: events and bindings in core, MolViewSpec's shared code, Export) | medium (size check) | the built entries |
| hover, the plugin's part (from the engine's hover event to `models.hover` and label lines, lazily computed) | 0 B allocated in steady state with no listener; one event object with a listener | perf tier (`test:perf`), quick representative | 1cbs, a pointer path of 200 moves |
| scene derivation after one change | proportional to the change: ≤ 1 ms at 10,000 cells | quick (10,000 cells), heavy (scaling to 100,000) | a generated tree |
| the inspector's full form render (cartoon with chain-id, about 60 params) | one frame (≤ 16 ms), an edit re-renders the changed field only | medium (browser event order) | the form's story |
| session open, 2,000 cells and 20 steps | ≤ 2 s (Node) | heavy | a generated session |
| checkpoint at 10,000 cells | ≤ 50 ms, ≤ 20 MB retained | heavy | a generated tree |
| a pure preset's build on a 1,000,000-atom structure's facts | ≤ 16 ms | heavy; a 10,000-atom representative quick | generated facts |
| bridge coalescing | one model write per engine state update | quick | 1cbs |

The fallback triggers, and the bare engine at GATE 1 (Apple M4, Node, slice 0's measurements):

| Budget | Trigger (the bare engine) | The bare engine now |
|---|---|---|
| startup | the bare process past 300 ms | 132–150 ms; construct and init 5.6–9.4 ms |
| heap | the bare engine's growth at startup past 10 MB | 16.6–18.9 MB after GC; growth 0.6–1.1 MB |
| bundle | the minimal engine past 1.2 MB gzipped | 1,031 kB minimal, 1,266 kB default |
| checkpoint at 10,000 cells | the same numbers on retained heap | 3.1–3.2 ms snapshot, 28.5–29.6 ms restore, 0.86 MB |

Both GPU backends are in the minimal bundle (the engine's context imports Canvas3D statically); the bundle trigger
leaves 170 kB before that must move.

The hover guard covers the plugin's part only: the engine's interaction events allocate per hover tick in
`@molstar/graphics` (a new event, page position and loci); making that path allocation-free is graphics work in the
rxjs lane. The plugin's hover state updates in place and computes its target and label only when read.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import {
  createStructPlugin,
  DefaultStructPluginSpec,
  domCanvasHost,
  MinimalStructPluginSpec,
  type MvsLoadingExtension,
  type PluginRegistryEntry,
  type StructCommand,
  type StructExtension,
} from '../api/index.js';

declare const canvasElement: HTMLElement;
declare const MyTransform: PluginRegistryEntry;
declare const MyProperty: PluginRegistryEntry;
declare const MyMvsExtension: MvsLoadingExtension;

export async function examplePluginInNode() {
  // A full plugin in Node: no canvas, everything through commands; the defaults are Node-safe.
  const plugin = await createStructPlugin(DefaultStructPluginSpec());
  await plugin.commands.run('data.load-entry', { ids: ['1cbs'], source: 'pdb' });
  await plugin.settle();
  plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').length; // 1

  // The same through the typed API.
  await plugin.api.data.loadEntry({ ids: ['1cbs'] });
  await plugin.api.selection.set({ target: 'ligand' });

  // Read state as values; subscribe through reactive states (a state replays its current value first).
  const stop = plugin.models.selection.summary.subscribe((s) => console.log(s.label));

  // Attach a canvas (browser; `domCanvasHost` is @molstar/struct-viewer's), or an offscreen renderer (Node, for images):
  // a view, 'main'. Before the first load until the engine's attach-after-load lands (Lifetime).
  const view = await plugin.attachCanvas(domCanvasHost(canvasElement));
  await plugin.commands.run('camera.reset', { view: view.id }); // `view` optional: the only one in v6
  const png = await view.image({ size: { width: 1920, height: 1080 } });

  // A minimal plugin: loads mmCIF, draws two presets, nothing else.
  const tiny = await createStructPlugin(MinimalStructPluginSpec());

  stop.unsubscribe();
  plugin.dispose();
  return { png, tiny };
}

// An extension that needs the engine: registers a transformer and a custom property; its user actions are commands.
export const MyExtension: StructExtension = {
  id: 'my-ext',
  title: 'My extension',
  engine: { registry: [MyTransform, MyProperty] }, // registered and unregistered by the plugin
  engineHook: ({ registrar }) => {
    // only for what has no declarative form
    registrar.mvsExtension(MyMvsExtension);
  },
  commands: (_ctx) =>
    [
      /* StructCommand[] */
    ] satisfies StructCommand[],
};
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/plugin-context.ts`.

## Defaults

Draws nothing: "the plugin" here is the headless `StructPlugin`, and its views are canvas and DOM views a host mounts; what its
models feed is drawn by [views.md](views.md), the shell and one view per model. **Mock**: `Viewer/Viewer` (the mock retired) (the default UI as
views over the models, with the stand-ins in the panel's place). **Precedent**: an editor's core, its UI a client of the
same commands.

## Configuration

Convention for every draft: `config.<area>.<item>` (the plugin spec's configuration), `viewerSpec.<area>.<item>` (the
viewer spec), `options.<port>` (ports, per instance).

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.settle.timeoutMs` | 30 000 | long loads settle; a hang still fails | `Infinity`; per call (`SettleOptions.timeoutMs`) |
| `config.settle.frames` | true | a settled view has drawn what it asked for | false (per call) |
| `config.views.max` | 1 | the engine has one Canvas3D | more once viewports of one scene are built (v6.x) |
| `config.views.defaultId` | `'main'` | sessions and commands name it when no view is given | a host's id |
| `config.engine.behaviors` | the dynamic engine behaviors the spec's features list | ignored engine parts cost startup | the engine's default behaviors |
| `config.history.limit` | 10 steps (confirmed at GATE 1) | a checkpoint holds the engine's tree; ten bound the memory, and bind first (a 10,000-cell checkpoint retains 0.86 MB) | 1–100 |
| `config.history.maxCheckpointBytes` | 200 MB in all, counted as retained heap, not JSON (confirmed at GATE 1) | checkpoints of a large scene cost with it; 200 MB is about 230 steps at 10,000 cells | a host's |
| `config.preview.maxAtoms` | 500,000 | a preview past it costs more than it shows | a host's |
| `options.persistKey` | none; the app's `struct-viewer` | namespaces every stored key; one plugin per key on a page | a host's |

## Rejected alternatives

- **A new context from scratch now**: MolViewSpec's loaders, the transforms and the presets read the engine's members
  (registries, state, snapshot list, assets); rebuilding that surface before the UX exists spends the first slices on
  what users do not see. Kept as the last row of the replacement list.
- **Exposing the engine** (`plugin.engine` public, as an escape hatch): every host that uses it pins the engine's
  surface and the replacement list stops being possible.
- **Wrapping the engine's managers one to one** (a model per manager): carries the engine's shape (its hierarchy, its
  selection) into the plugin's API; the models here are the plugin's own concepts, fed by the engine where it has the
  data.

## Consequences

- `@molstar/struct-plugin` depends on `@molstar/plugin` (core, not its UI), `@molstar/mvs` and `@molstar/seqx-core`
  (`packages.md`).
- Every feature row in `features.md` names a model or a command here; a row whose plugin part is "engine, used
  directly" still has a command.
- [composition.md](composition.md), Behaviors: `plugin.behaviors` and `models.behaviors`; the engine's own behaviors
  keep their name with "engine" in front, here and in the ownership table.
- `session.md`'s data level is the engine's tree serialized at save; its snapshots part waits on MolViewSpec's port
  (provisional there).
- The engine bridge is a hot file of slice 1: one lane owns it.
- **Slice 0, a spike before slice 1** (days, no UI): the engine wrapped headless with the minimal spec; save then open
  of every built-in transformer's params as a session (the ref ↔ id map, the non-JSON params listed with a serializer
  or "not saved" each); a bare engine's startup, heap and bundle measured as the baseline; the settle sources checked.
  Its findings fixed the budgets above at GATE 1, listed the counters settle needs (Settle) and the reads that bypass
  the asset manager (security.md, the replacement list).
- **Engine changes**, each a lane and an entry in `.v6/plans/breaking-v6-changes.md` where it breaks: attaching a canvas
  after load and detaching it (slice 1); a clock for the animation loop (when canvas.md's animations are built); tiled
  image export (the export slice, canvas.md); the pending counters settle needs (Settle's table, slice 1); the
  canvas's click slop as a setting and volume streaming over a camera model, its queue dropped when it goes (slice-2,
  ENGINE2).

## Tensions

- **Engine managers constructed but unused**: closed at GATE 1 (the author, 2026-11-25). Skipping layout, toast, the
  hierarchies, component and measurement managers saves about 0.4 ms of 5.6–9.4 ms, 0.1 MB of 16.6–18.9 MB and 17 of
  51–71 subscriptions: no engine change; the replacement list's last row stays the answer if that changes.
- **Checkpoints of the engine's tree** cost with the scene, where revisions of a repr tree would share structure;
  bounded by bytes, and the trigger of the session-tree row of the replacement list.

## Self-check

- Claim: wrapping the engine whole gets parity sooner with no loss of the plugin's own shape.
- Negated: the engine's shape leaks into the plugin (its managers' state becomes the plugin's truth, its types into
  the API). The ownership table and the private engine guard that; what remains is the engine's tree as the truth
  for `data` (review 1, A1) and the snapshot list, each a replacement-list row with its trigger.
- Built or planned: the bridge's subscription count, the settle sources, the undo table and the startup measurement
  are tested in slices 0 and 1; the replacement list is read at every fold-back.

## In the specs

| Decision | Where |
|---|---|
| The object and its public type; the engine private | plugin › The plugin |
| The ownership table | plugin › Ownership |
| The minimal engine spec, its behaviors listed by feature | plugin › Engine |
| One bridge file is the only rxjs; the engine moves later | plugin › Engine bridge |
| Commands as transactions with checkpoints; undo scope; previews as overlays | plugin › Commands |
| The models | plugin › Models |
| Behaviors: the contract, `plugin.behaviors`, preferences | plugin › Behaviors |
| Lifetime, two plugins on a page | plugin › Lifetime |
| Ports and their defaults | plugin › Ports |
| Error codes | plugin › Errors |
| Settle | plugin › Settle |
| Performance budgets | plugin › Performance |
| The replacement list | design-only: a plan for future slices, read at each fold-back |
