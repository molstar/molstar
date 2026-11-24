# Plugin context: a headless `StructPlugin` over the Mol\* plugin engine, wrapped whole and used narrowly

**Provisional: for review with the other drafts.**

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
  on<K extends keyof StructEvents>(kind: K, fn: (e: EventOf<K>) => void, filter?: EventFilter): () => void;
  readonly issues: State<readonly Issue[]>;                 // what composition and loading reported
  settle(options?: SettleOptions): Promise<SettleResult>;  // all pending work done (tasks, commits, reconciles, frames asked for)
  readonly views: ReadonlyState<readonly StructView[]>;     // the attached views; one in v6 (Views, below)
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;   // a view on the host's canvas, or offscreen
  detachCanvas(view?: StructView | string): void;          // the view, else every view; the scene stays
  dispose(): void;
}
```

`plugin.engine` exists on the implementation and is not on the public type. Nothing public returns or accepts a
`PluginContext`, a `StateObjectCell`, an rxjs observable or an immutable.js collection.

### Guardrail 1: the engine is private

- The engine is constructed, owned and disposed by the plugin. Models, commands and the API read and write it; their
  signatures use the plugin's own types (refs as strings, `repr` nodes, `Loci` only where `@molstar/model` already
  speaks it, see Tensions).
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
| State tree (data) | engine, used directly; `models.scene` derives from it | the reconciler, cells, transforms and versions are the library; rebuilding them is out of scope |
| State tree (behaviors) | engine, used directly, behind `models.settings` | behaviors stay where custom properties and representations expect them |
| Builders | engine, used directly | the state builder is how cells are made |
| Presets (hierarchy, representation) | new model (`plugin.models.presets`: registry, apply as one patch) over wrapped engine presets until ported ([presets.md](presets.md)) | a preset previewed, undone in one step and recorded in the session needs data out, not effects |
| Formats, format registry | engine, used directly; `models.formats` lists them | the registry already dispatches by extension and content |
| Transforms | engine, used directly | the session's data level is these cells (`session.md`) |
| Canvas3D and its context | engine, used directly, behind a `StructView` created by `attachCanvas` | one renderer in v6; the plugin's API is plural so more views need no break (Views) |
| Representation and theme registries | engine, used directly; `models.registries` lists them for forms and pickers | registered by the spec's entries |
| Custom properties | engine providers; the lifecycle (on demand, status per structure, cancellation) is a model (`models.properties`, [scene-model.md](scene-model.md)) | consumers attach what they need; the session keeps which are on |
| Structure hierarchy | model (`models.scene`), derived per changed node from the tree, with a kind registry ([scene-model.md](scene-model.md)) | the scene panel's rows, with the plugin's own grouping and lazy contents; the engine's hierarchy is not read |
| Component manager | model (`models.scene` options) and commands; engine builders do the work | scene options (hydrogens, quality, material) are session state the plugin owns |
| Selection | model (`models.selection`: the live selection as view state, its additions, named selections as committed targets; [selection.md](selection.md)), written into the engine's marks | the engine marks what the model says; no groups: named selections are the saved form |
| Focus | model (`models.focus`), written into the engine's focus representation and camera | transient: one focus and a short history, never saved ([selection.md](selection.md), Focus) |
| Hover, highlight | model (`models.hover`) fed by an adapter over the engine's interactivity; highlight written back; picking and marking through the engine's interactivity; the hover model, channels and labels are the plugin's ([interaction.md](interaction.md)) | transient; the hover label and Seq\*'s link read the model |
| Interactivity (picking, granularity, click owners) | engine via adapter | the canvas events are the engine's; the model sets granularity and owners |
| Camera | model (`models.camera`), keyed by view id, written into each view's Canvas3D | a session level; snapshots and transitions read it |
| Snapshots | engine via adapter, **provisional** | the MolViewSpec runtime writes the engine's snapshot list; `models.snapshots` mirrors it until MolViewSpec has a port (`session.md`, MolViewSpec) |
| Measurements | model (`models.measurements`) over engine cells | the measurements are tree cells; the model lists and labels them |
| Volume manager | model (`models.volumes`) over engine cells | iso levels, channels and streaming as rows |
| Animation (built-in animations, the loop) | engine's registry and loop, behind `models.animation`; time from the clock port ([canvas.md](canvas.md)) | tests and video step frames deterministically |
| Trajectory frames | model (`models.trajectory`) over engine cells | the player's state |
| Layout | not used | the UI's (`@molstar/ui` shell) |
| Toasts, task overlay | not used; `models.tasks` and `models.log` bridge the engine's task and log events | `@molstar/ui`'s `StatusModel` and `LogModel` show them |
| Log | model (`models.log`, a `LogModel`) fed by the engine's log | one log for plugin and engine |
| Commands | model (`plugin.commands`, `@molstar/ui`'s `CommandManager`); engine commands called inside handlers only | one command surface |
| Behaviors (camera controls, snapshot keys, loci highlight) | the minimal set the engine needs, listed in the engine spec; key bindings are the plugin's keymap | keys go through one keymap |
| Drag and drop | model (the plugin's open dispatch, `formats.md`); engine handlers called for formats that register one | one drop path |
| Settings | model (`models.settings`): canvas, renderer, interactivity, scene options, behaviors' params | one settings model the Settings view and the session read |
| Undo history | model (`models.history`, `@molstar/ui`'s `HistoryModel`) | checkpoints are session revisions (`session.md`) |
| Markdown extensions | engine, used directly, for snapshot descriptions | MolViewSpec stories use them |

### Guardrail 3: a minimal engine spec

- The plugin composes the engine's `PluginSpec` from its own spec: the registry entries its features and extensions
  bring, and only the behaviors they need. The engine's default behaviors are not taken as a block; each one the
  plugin includes is listed with the feature that needs it.
- The engine's managers are constructed with it (they are fields of the engine, not optional); "ignored" means no
  plugin code calls them and no view shows them. Their subscriptions are a cost; slice 1 measures it.
- **Measured in slice 1**: startup to `createStructPlugin` resolved and heap after it, for the minimal and the default
  spec, against a bare engine with no behaviors (Node, the medium lane; a bound in `itWithin` heavy). The numbers set
  the budgets in the slices' plans.

### Guardrail 4: no rxjs

- The author (2026-11-24): "we should move packages/plugin to core/src/reactive as part of this." `@molstar/plugin`
  (and `@molstar/graphics`, the hover source) move from rxjs to `@molstar/core/reactive` in an early lane of the first
  slice ([events.md](events.md), The engine on `@molstar/core/reactive`). The engine bridge then adapts shapes only (an
  engine `BehaviorSubject` read as a `ReadonlyState`, engine streams as the sources of `plugin.events`); no rxjs
  anywhere in Struct\* or the moved packages (a lint rule).
- A bridge unsubscribes on dispose; a test counts live subscriptions after dispose (zero).
- Engine events that fire during a state update are coalesced to one model write per update.

### Guardrail 5: the replacement list

Each engine part the plugin leans on, with what would replace it and the trigger.

| Engine part | Replacement | Trigger |
|---|---|---|
| Snapshot manager | `models.snapshots` as the owner, steps as session patches | MolViewSpec's runtime takes a sink port for its cells and steps |
| Interactivity, loci labels | the plugin's picking adapter over Canvas3D | a hover or picking change the engine's managers cannot take, or the hover hot path's allocation bound failing |
| Structure selection and focus managers | not used from the start | — |
| Behaviors for keys (camera controls, snapshot controls) | the plugin's keymap commands | slice 1, if the behaviors' bindings conflict with the keymap |
| Builders and presets | kept | a session or command need they cannot meet |
| The engine as a whole | a context implementing only what transforms and MolViewSpec read (registries, assets, bond providers, substructure parent, log, task runner) | startup or memory past the budget slice 1 sets, or the engine's managers getting in the way of a model |

### Lifetime

- `createStructPlugin(spec, options?)` composes the engine spec, constructs the engine, runs its `init()`, registers
  the spec's features and extensions in order (all or nothing: a failed registration undoes the earlier ones and
  rejects with a coded error), builds the models and commands, and resolves. No canvas until `attachCanvas`.
- `attachCanvas(host, { id })` creates a view: Canvas3D on the host's canvas (the browser) or an offscreen renderer
  (Node, through the headless port), and returns its `StructView`. `detachCanvas(view)` removes it and keeps the
  scene. The session never depends on a canvas having existed.

### Views

The author (2026-11-24): the plugin's API supports several canvases out of the box, one used for now; a scene per
view "changes the data model a lot, and perhaps should wait till 7.0". So the API is plural and the capability is one.

```ts
interface StructView {
  readonly id: string;                         // 'main' for the first unless given
  readonly camera: CameraModel;                // also plugin.models.camera.view(id)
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
- **Two plugins on a page**: nothing is global. Each plugin has its own engine, keymap scope, asset manager (unless
  the host passes a shared one), history and storage namespace (`options.persistKey`). Commands are scoped to the plugin
  whose UI has focus (`@molstar/ui`'s `data-msui-scope`).

### Ports

Passed in `options` (§compose-through-ports); defaults for a browser and for Node.

| Port | What | Browser default | Node default |
|---|---|---|---|
| `assets` | fetch, files, archives; held bytes for saving; one manager for the engine, the plugin, Seq\*'s data store and the session ([composition.md](composition.md), Ports and options) | a new `DefaultAssetManager`, passed to the engine's `assetManager` factory, disposed with the plugin | the same, with Node `fetch`; tests a fixture manager |
| `storage` | settings, keymap, layout, recents, saved presets and sessions, the light restore ([persistence.md](persistence.md)) | none in the library (in memory for the run); the app passes `browserStorage()` (IndexedDB with a `localStorage` mirror for the theme), keys under `persistKey` | in memory |
| `clock` | time and frames (`now`, `requestFrame`) | `@molstar/ui/dom`'s `DomHost` | a manual clock (tests step it) |
| `canvas` | a canvas host and its renderer backend | the DOM canvas the viewer mounts | none, or the headless renderer (`gl`) |
| `files` | saving a file (download) | an anchor download | writes to a path or returns bytes |

### Errors

- Coded errors (`CodedError`), codes namespaced `struct.<area>.<what>` (`struct.load.unknown-format`,
  `struct.session.v5.unknown-transformer`, `struct.plugin.disposed`), cataloged per area in the plugin's `_spec`
  (§cataloged-codes). Engine errors are caught at the bridge and wrapped with a code and the engine message as
  detail.
- Cancellation is the `aborted` result class, never a failure and never logged as an error (§cancellation-codes;
  [reporting.md](reporting.md)).

### Settle

`plugin.settle()` resolves when no engine task runs, no state update is in flight, the bridges have written, the
models' derived states are computed and no frame the plugin asked for is pending. Tests wait on it, never on a fixed
step. It is parametrized per call:

```ts
interface SettleOptions {
  timeoutMs?: number;        // default: the plugin's `settle.timeoutMs` (30 000); `Infinity` waits for ever
  signal?: AbortSignal;      // the caller's cancellation; settle rejects with `aborted`
  frames?: boolean;          // wait for frames the plugin asked for too (default true; false for a headless check)
  onTimeout?: 'reject' | 'resolve';   // default 'reject' with `struct.plugin.settle-timeout`; 'resolve' returns
                                      // the pending work instead, for a caller that only wants to know
}
interface SettleResult { settled: boolean; pending: readonly PendingWork[] }   // what was still running, by kind and label
```

A timeout names what is still pending (a task's label, a lazy part, an engine update). The plugin-wide default is a
configuration item; a test or a host passes its own per call.

### Performance guards

From the principles (§performance-tested, §zero-alloc-hot-loops):

- **Startup and memory** (Guardrail 3): bounds at every gate, set from slice 1's measurement.
- **Hover hot path**: a pointer move over a loaded structure to the hover model's write and the label's lines
  allocates nothing in steady state (the allocation guard, `test:perf`), with a quick representative in the quick lane.
- **Scene model on a large tree**: deriving `models.scene` after one change is proportional to the change, not to the
  tree (a scaling test, heavy; a 10 000-cell representative quick).
- **Bridge coalescing**: one model write per engine state update (a counting test, quick).

### Code mocks

```ts
import { createStructPlugin, DefaultStructPluginSpec, MinimalStructPluginSpec } from '@molstar/struct-plugin';

// A full plugin in Node: no canvas, everything through commands.
const plugin = await createStructPlugin(DefaultStructPluginSpec(), { clock: manualClock() });
await plugin.commands.run('data.load-entry', { ids: ['1cbs'], source: 'pdb' });
await plugin.settle();
plugin.models.scene.value.structures.length; // 1

// The same through the typed API.
await plugin.api.data.loadEntry({ ids: ['1cbs'] });
plugin.api.selection.set({ query: 'ligand' });

// Read state as values; subscribe through reactive states.
const stop = watch(plugin.models.selection.summary, (s) => console.log(s.label));

// Attach a canvas later (browser), or an offscreen renderer (Node, for images): a view, 'main'.
const view = await plugin.attachCanvas(domCanvasHost(canvasElement));
await plugin.commands.run('camera.reset', { view: view.id });   // `view` optional: the only one in v6
const png = await view.image({ width: 1920, height: 1080 });

// A minimal plugin: loads mmCIF, draws two presets, nothing else.
const tiny = await createStructPlugin(MinimalStructPluginSpec());

plugin.dispose();
```

```ts
// An extension that needs the engine: registers a transformer and a custom property; its user actions are commands.
export const MyExtension: StructExtension = {
  id: 'my-ext',
  title: 'My extension',
  engine: { registry: [MyTransform, MyProperty] },          // registered and unregistered by the plugin
  engineHook: ({ engine, registrar }) => {                  // only for what has no declarative form
    registrar.mvsExtension(MyMvsExtension);
  },
  commands: (ctx) => [/* StructCommand[] */],
};
```

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `settle.timeoutMs` | 30 000 | long loads settle; a hang still fails | `Infinity`; per call (`SettleOptions.timeoutMs`) |
| `settle.frames` | true | a settled view has drawn what it asked for | false (per call) |
| `views.max` | 1 | the engine has one Canvas3D | more once viewports of one scene are built (v6.x) |
| `views.defaultId` | `'main'` | sessions and commands name it when no view is given | a host's id |
| `engine.behaviors` | the minimal set the spec's features list | ignored engine parts cost startup | the engine's default behaviors |
| `history.limit` | 10 steps | a session checkpoint holds a tree; ten bound the memory (`session.md`) | by size |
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
- `session.md`'s data level is the engine's tree; its snapshots part waits on MolViewSpec's port (provisional there).
- The engine bridge is a hot file of slice 1: one lane owns it.

## Tensions

- **`Loci` in the plugin's types.** Selection, hover and focus speak `StructureElement.Loci` in the engine and in
  `@molstar/model`; the plugin's models could expose `Loci` (cheap, ties the API to the model package) or their own
  target type (a query or a bundle, serializable, what the session stores). Recommended: the models hold
  serializable targets (a query plus a resolved bundle per structure), with `Loci` available from a helper; the hover
  model holds `Loci` only internally (hot path).
- **Engine managers constructed but unused** cost subscriptions and memory; if slice 1's measurement shows a real cost,
  the engine's constructor needs a way to skip managers (a change to `@molstar/plugin`, the author's call).
- **The default canvas port** wants the viewer's mount; a headless host that later mounts the viewer must be able to
  hand the canvas over without reloading (`attachCanvas` after load).

## Self-check

- Claim: wrapping the engine whole gets parity sooner with no loss of the plugin's own shape.
- Negated: the engine's shape leaks into the plugin (its managers' state becomes the plugin's truth, its types into
  the API). The ownership table and the private engine guard that; what remains is the snapshot list (provisional,
  with a trigger) and `Loci` (a tension above).
- Built or planned: the bridge's subscription count, the settle contract and the startup measurement are tested in
  slice 1; the replacement list is read at every fold-back.

## In the specs

| Decision | Where |
|---|---|
| The object and its public type; the engine private | plugin › The plugin |
| The ownership table | plugin › Ownership |
| The minimal engine spec, its behaviors listed by feature | plugin › Engine |
| No rxjs; the engine on `@molstar/core/reactive` | plugin › Engine bridge |
| Lifetime, two plugins on a page | plugin › Lifetime |
| Ports and their defaults | plugin › Ports |
| Error codes | plugin › Errors |
| Settle | plugin › Settle |
| Performance guards | plugin › Performance |
| The replacement list | design-only: a plan for future slices, read at each fold-back |

## Gate questions

1. **Models hold serializable targets, not `Loci`**: settled by [selection.md](selection.md) (`Target`; `Loci` from the `loci` entry and inside the hover path).
2. **The extension hook to the engine** (`StructExtension.engine`): recommended yes, one hook with a registrar that
   undoes; nothing else of the engine reaches an extension.
3. **History limit of 10 steps** (configurable: `history.limit`) by count (as before) or by size: recommended count for now, size once checkpoints
   are measured.
4. **`settle(options)`**: a timeout by default (30 s, coded, the plugin's configuration: `settle.timeoutMs`), per call `timeoutMs`,
   `signal`, `frames` and `onTimeout`: recommended yes.
