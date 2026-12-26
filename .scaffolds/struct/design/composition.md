# Composition: a plugin from a spec of features and extensions; a viewer from a spec of views over it

## Intent

The author: "We should still use the 'spec composition', be able to compose a minimal plugin for users that want it",
"the plugin should be composable", "if people want, they should be able to have their own custom UI easily".

A host composes the **plugin** (headless: what it can load, show and do) from one plain-data spec, and separately the
**viewer** (the default UI: which panels, tabs, toolbar items and forms) from another. The default composition is the
app, `apps/struct-viewer`; a minimal plugin loads and draws a structure with nothing optional; a custom UI is written
over the plugin's models and commands with none of our views. Every feature and every extension can be left out, and
an extension's UI is a separate entry, so a headless host never loads a view (F-COMPOSE-1…7).

## Precedents

- **The Mol\* plugin engine's spec** (registry entries, behaviors, config, layout): taken, the engine part of a
  feature is exactly that, composed into one engine spec. Not taken: React components and layout in the spec.
- **Seq\*'s viewer composition** (a spec function, extensions with a plugin part and a viewer part): taken, the split
  and `Default…Spec()` functions.
- **Editor extension manifests** (VS Code's `contributes`: commands, keybindings, views declared before the code
  loads; activation on first use): taken, lazy extensions with a stub that declares what they contribute.

## Decision

### Two specs, two packages

```ts
// @molstar/struct-plugin (headless)
const plugin = await createStructPlugin(spec: StructPluginSpec, options?: StructPluginOptions);

// @molstar/struct-viewer (the default UI)
const viewer = await createStructViewer(plugin, element: HTMLElement, viewerSpec?: StructViewerSpec);
```

- **The plugin spec says what the plugin can do**; **the viewer spec says how the default UI shows it**. The viewer
  reads only `plugin.models` and runs only `plugin.commands`, the same surface a custom UI has: our views are not
  privileged. Why: a custom UI that is "easy" is one that has everything ours has.
- **Plain data, ordered lists, nothing resolved by name**: a spec holds the features and extensions themselves, never
  their ids looked up in a global registry; a default is a fresh value from a function, so a host edits its copy.

### The plugin spec

```ts
interface StructPluginSpec {
  features: (StructFeature | LazyStructExtension)[];      // ordered; dependencies first (checked); a lazy built-in
                                                          // (the sequence feature) by its stub
  extensions?: (StructExtension | LazyStructExtension)[]; // other packages' features, eager or lazy
  config?: StructPluginConfigPatch;   // `config.<area>.<item>`: a patch over `DefaultStructPluginConfig()`, every item
                                      // optional at any depth (history, presets, session, security, …);
                                      // ports are options
  overrides?: StructOverrides;        // by part id (a built-in feature, `<owner>.command.<id>`, a behavior's id):
                                      // null removes, an object patches, a behavior with the same id replaces
  finalize?(engine: EnginePluginSpec): EnginePluginSpec;  // the last word on the composed engine spec
}
```

### Ports and options: what an instance is given

The spec says what the plugin can do and is plain, shareable data; **the options give one instance its ports**, the
host's side of every effect ([plugin-context.md](plugin-context.md), Ports). **The plugin's defaults are Node-safe**
(no DOM: a manual clock, bytes returned, memory storage, no canvas, no media), so `createStructPlugin(spec)` alone works in Node
and in a browser; the DOM ports are `@molstar/struct-viewer`'s `domPorts()`, which the viewer's hosts and the app pass.

```ts
interface StructPluginOptions {
  assets?: AssetManagerProvider;      // fetch, files, archives, held bytes; default: a new DefaultAssetManager per plugin
  storage?: StructStorage;            // what is kept between visits (persistence.md); default: in memory for the run
  clock?: StructClock;                // now, frames; default: a manual clock (frames when stepped or asked)
  files?: StructFileSink;             // saving a file; default: the bytes returned ({ name, bytes })
  canvas?: CanvasHostFactory;         // default: none (headless); `headlessCanvasHost()` for images in Node
  media?: StructMediaPort;            // plays a description's audio (markdown.md); default: none, `audio.*` unsupported
  policy?: AssetPolicy;               // the read policy (security.md); default: the library's
  persistKey?: string;                // namespaces storage; one plugin per key on a page (Several plugins)
}

// @molstar/struct-viewer: the DOM ports (the DOM host's frames, an anchor download, the DOM canvas, an
// `HTMLAudioElement` player, key scoping to the viewer's subtree); the app adds `browserStorage()`.
const ports = domPorts();

// The engine's own factory shape, passed through to it unchanged: one manager serves the engine (transforms,
// MolViewSpec), the plugin's loads, Seq*'s data store (range reads, its archives) and the session's held assets.
type AssetManagerProvider = () => {
  manager: AssetManager;              // @molstar/core/util/assets
  disposeWithPlugin?: boolean;        // true when omitted; false for a manager shared by several plugins
};
```

- **The asset manager is a port, not a feature.** Every read of a URL or a file, by any feature or extension, goes
  through `plugin`'s one manager (through the engine's for the engine's transforms); none constructs its own. Why: one
  byte cache, one place for network options (headers, credentials, a proxy, an offline cache), one set of held bytes
  a `.molsx` save collects (session.md, Assets), and one place a host bounds memory.
- **The read policy wraps it** ([security.md](security.md)): the plugin wraps the manager given (or its default) in a
  policy-checking manager whose `resolve` judges every read by its origin, taken from the scope of the load command
  that runs it; a host passing its own manager passes its policy too (`options.policy`).
- **A host replaces it** for authenticated or proxied reads, a service worker cache, a test's fixture server, or a
  manager shared by several plugins on a page (`disposeWithPlugin: false`: the host disposes it). Its conformance
  suite (`@molstar/core/util/assets-conformance`) is what a host's manager must pass.
- **Node**: the default manager with Node's `fetch`; tests give a fixture manager that never reaches the network
  (root `AGENTS.md`, Tests).
- **Ports are not in a session** and not in the spec: a session saved with one manager opens with another; a spec is
  the same on every page.

```ts
// Two viewers on one page sharing one byte cache; the host owns the manager.
const assets = new DefaultAssetManager();
const shared: AssetManagerProvider = () => ({ manager: assets, disposeWithPlugin: false });
const a = await createStructPlugin(DefaultStructPluginSpec(), { assets: shared, persistKey: 'left' });
const b = await createStructPlugin(DefaultStructPluginSpec(), { assets: shared, persistKey: 'right' });

// A test: fixtures only, headless.
const plugin = await createStructPlugin(MinimalStructPluginSpec(), { assets: fixtureAssets('1cbs.bcif') });
```

### A feature

```ts
interface StructFeature {
  id: string;                         // 'structure', 'selection', 'measurement', 'snapshots', …
  title: string;
  depends?: string[];                 // feature or extension ids that must come first
  engine?: {                          // what it needs in the wrapped Mol* plugin engine
    registry?: PluginRegistryEntry[]; // formats, transforms, representations, themes, presets, custom properties
    behaviors?: PluginSpec.Behavior[];
    config?: [PluginConfigItem, unknown][];
  };
  models?(ctx: StructFeatureContext): Record<string, ReactiveModel>;   // joins plugin.models
  commands?(ctx: StructFeatureContext): StructCommand[];                // joins plugin.commands
  groups?: CommandGroup[];
  settings?: PD.Params;               // a group in plugin.models.settings
  session?: {                         // the levels and node kinds it owns (session.md)
    transformers?: StateTransformer[]; // the transformers it brings, listed: the session language is generated from them
    kinds?: SessionKind[];
    translate?: V5Translator[];       // its part of reading v5 sessions
  };
  formats?: StructFormat[];           // file extensions and sniffers it reads (load, drop)
  presets?: StructPreset[];           // hierarchy and representation presets (presets.md)
  targets?: {                         // what targets it reads (selection.md)
    languages?: QueryLanguageEntry[]; // query languages (MolScript, PyMOL, VMD, Jmol, an extension's); the default and
                                      // the list are selection.md's configuration
    keywords?: TargetKeyword[];       // keywords ('ligand', 'water', an extension's)
  };
  labels?: LabelProvider[];           // hover label lines (interaction.md)
  events?: Record<string, EventDeclaration>;   // its events under plugin.events.ext[id] (events.md)
  properties?: CustomPropertyEntry[]; // custom properties it attaches on demand (scene-model.md)
  behaviors?: StructBehavior[];       // what it does on its own, registered by default (Behaviors, below)
  init?(ctx: StructFeatureContext): void | (() => void);  // wiring, never a reaction; returns its disposal
}

// A command: @molstar/ui's CommandDefinition plus what the plugin needs (commands.md has the semantics). One
// definition per operation, no operation layer under it; `plugin.api` is generated from these. `CommandDefinition` is
// generic in its context only and its `run` returns an untyped `CommandResult`: a Struct* command types its args and
// its result's `data` (the caller's `value`), and gets the run's options as a fourth argument (commands.md). The base's `view` (open where it lives) is the
// viewer's, mapped by the viewer spec, never in a plugin definition.
interface StructCommand<P extends object = object, R = unknown>
  extends Omit<CommandDefinition<StructCommandContext>, 'run' | 'view'> {
  run(args: P, ctx: StructCommandContext, signal: AbortSignal, options: StructRunOptions): Promise<CommandResult & { data?: R }>;
  effect: CommandEffect;               // @molstar/ui's ('commit' | 'view' | 'transient' | 'read' | 'output' | 'history'):
                                      // decides undo and concurrency (plugin-context.md, Commands and undo)
  safe?: boolean;                     // may run from a link in a description (security.md); view and read only
  cancellable?: boolean;              // default true; false says the run cannot stop (reporting.md)
  reshapesScene?: boolean;            // its result changes the scene's shape (the scene panel re-derives groups)
  view?: boolean;                     // takes an optional `view` (camera, image commands; plugin-context.md, Views)
  dryRun?(args: P, ctx: StructCommandContext, signal: AbortSignal, options?: StructRunOptions): Promise<DryRunResult>;  // what would change, changing nothing
  coalesce?: string;                  // runs with the same key coalesce into one undo step (a drag)
  needs?: string[];                   // features or extensions the command needs (lazy ones load first)
  record?: boolean;                   // kept in the record of runs (default true)
}
// One registration adapter in the plugin makes each StructCommand ui's CommandDefinition: `needs` folded into `when`
// (`struct.command.needs-missing`), the `safe` check on a `link` origin (ui cannot know `safe`), the typed args narrowed.

// What `engineHook` gets: the engine and a registrar whose registrations are undone with the extension.
interface StructEngineContext {
  readonly engine: EnginePluginContext;
  readonly models: StructModels;
  readonly registrar: {
    mvsExtension(extension: MvsLoadingExtension): void;
    registryEntry(entry: PluginRegistryEntry): void;
    behavior(behavior: EngineBehavior): void;
    add(dispose: () => void): void;   // anything else, with its undo
  };
}
```

- **Built-in features** are the plugin's own: `core` (always: context, commands, history, log, tasks, settings, the
  session, the target reader; never removed, a spec without it fails), `data`, `scene`, `structure`, `component`,
  `representation`, `look`, `annotation`, `selection`, `focus`, `camera`, `measurement`, `superposition`,
  `trajectory`, `volume`, `particles`, `shape`, `state-tree`, `clipping`, `move`, `animation`, `snapshots`, `export`,
  `sequence` (Seq\*, lazy), `mvs` (MolViewSpec), `remote-states` (opt-in). Each is exported on its own, so a host
  imports only what it composes.
- **A feature's context** (`StructFeatureContext`) gives the models, the commands, the settings, the session, the
  issue log and the internal engine handle. Built-in features use the engine; it is not on `StructPlugin`'s public
  surface ([plugin-context.md](plugin-context.md)).
- **Dependencies** are by id; a missing one fails creation with `struct.compose.missing-dependency` naming the feature
  and what it needs; a cycle or a duplicate id fails naming both (EC-12). Order in the list is kept; a dependency later
  in the list is moved before its dependent, with a warning.

### An extension

```ts
interface StructExtension extends StructFeature {
  version?: string;                   // written in a session's `requires`
  engine?: StructFeature['engine'];   // as a feature's
  engineHook?(ctx: StructEngineContext): void | (() => void);  // the imperative rest, with a registrar that undoes
  links?: LinkContribution[];         // description links mapped to its commands (markdown.md)
}

// @molstar/<ext>/struct-viewer: the extension's viewer part.
interface StructViewerExtension {
  id: string;                         // the same id as its StructExtension
  places?: PlaceContribution[];       // into the viewer's places (extensions.md): rows, inspector sections, export
                                      // sections, Home sections, tabs, the stage pane, overlays, tools, menus, …
  editors?: EditorContribution[];     // by command, provider, field format or param type (commands.md)
  forms?: Record<string, CommandFormView>;   // own forms by command id
  markdown?: MarkdownRendererContribution[]; // inline renderers for descriptions' image form (markdown.md)
}

interface LazyStructExtension {
  id: string; title: string;
  stub: {                             // declared before the code loads
    commands?: (Pick<StructCommand, 'id' | 'title' | 'category' | 'group' | 'shortcut' | 'scope'>
                & Partial<Pick<StructCommand, 'params' | 'effect'>>)[];   // params: the form before load
    formats?: StructFormat[];                                // the formats it owns (EC-54, EC-57: known before load)
    session?: { kinds?: string[]; v5?: string[] };           // its session kinds and v5 transformer ids
    generated?: { prefix: string; key?: RegExp }[];          // its generated commands' ids (EC-10)
    behaviors?: Pick<StructBehavior, 'id' | 'label'>[];  // registered when it loads; overrides checked against these
  };
  load(): Promise<StructExtension>;
  preload?: boolean;                  // not built in slice-1 (packages/struct/TODO.md)
}

// Marks a stub as lazy in a composition's list (the app's `lazy(stub)`).
declare function lazy(stub: LazyStructExtension): LazyStructExtension;

// @molstar/<ext>/struct-viewer, lazy: the viewer part loaded when its UI first shows.
interface LazyStructViewerExtension {
  id: string;
  load(): Promise<StructViewerExtension>;
}
```

- **Two entries per extension package**: `@molstar/<ext>/struct-plugin` (the `StructExtension`) and
  `@molstar/<ext>/struct-viewer` (its `StructViewerExtension`). The plugin spec takes the first; the viewer spec the
  second. A headless host imports only the first; nothing in it imports a view.
- **An extension is a feature from another package**, the same shape, plus a lazy form. Why one shape: built-ins and
  extensions are composed, overridden, left out and tested the same way.
- **Two ways to the engine**: `engine` is the declarative registry part (as a feature's), `engineHook` the imperative
  escape hatch; [plugin-context.md](plugin-context.md) and [extensions.md](extensions.md) use the same names.
- **A built-in's lazy engine part**: the `engine` shape a feature needs only for some runs (MolViewSpec's runtime
  registry and behavior), loaded from its chunk and registered through a registrar at the first run that needs it,
  undone at the feature's disposal: the extension host's route, for a built-in.

### Behaviors: what the plugin does on its own

The author (2026-11-25): "first class behaviors that have the register/update/unregister semantics, and not
"hardcoded features" .. the features could still be an abstraction over the behaviors in a way." **A behavior wires a
trigger (an event, a state, a gesture, a key) to an effect (a command)**, with params; it is registered, updated and
unregistered at run time, listed, switched off and replaced by id. Whatever the plugin does that nobody asked for in
the moment (frame the first load, follow the camera with tiles, run a click's command) is one.

```ts
// @molstar/struct-plugin
interface StructBehavior<P extends object = object> {
  id: string;                         // `<owner>.behavior.<name>`: 'camera.behavior.frame-on-load'
  label: string;                      // 'Frame the first load': the Settings row and the log's name for it
  description?: string;
  params: PD.For<P>;                  // its params, each with its default: the Settings form, checked on update
  enabled?: boolean;                  // its default on/off (on when omitted)
  triggers: BehaviorTrigger[];        // declared: listed ("Runs on: a load"), and the only streams its context opens
  explain?(params: P): { trigger: string; label: string }[];   // what it does per trigger, for Help ('canvas.click
                                                               // in Interact': 'Focus'); a replacement gives its own
  register(ctx: StructBehaviorContext, params: P): BehaviorHandle<P>;
}
interface BehaviorHandle<P> {
  update(params: P): void;            // new params while registered (checked before, by the plugin)
  unregister(): void;                 // the plugin ends its subscriptions and in-flight runs itself (Edge cases)
}

type BehaviorTrigger =
  | { event: StructEventKind | `ext.${string}.${string}` }   // an occurrence of plugin.events (events.md)
  | { state: keyof StructModels }                            // a state of a model: what is (events.md)
  | { gesture: string }               // a pointer gesture before its event: '<surface>.<gesture>', '*.click', '*'
  | { key: string };                  // a key in a keymap scope ('global', 'canvas', 'panel:<tab>', '*')

interface StructBehaviorContext {
  readonly id: string;
  readonly models: StructModels;      // read-only, as a host's
  readonly signal: AbortSignal;       // aborted by unregister
  // Each opens one declared trigger, checked against `triggers`; the plugin owns the subscription (ended by
  // unregister, a throw caught) and filters by the declared pattern.
  event<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void): void;
  event(kind: `ext.${string}.${string}`, fn: (e: unknown) => void): void;     // a declared extension event
  state<T>(model: keyof StructModels, select: (models: StructModels) => ReadonlyState<T>, fn: (value: T) => void): void;
                                      // `model` a declared one; `select` reads within it
  gesture(pattern: string, fn: (g: GestureInput) => string | undefined): void;  // a declared pattern; returns the
                                                                              // command it started: it took the gesture
  key(scope: string, fn: (k: KeyInput) => string | undefined): void;          // a declared scope; likewise for a key
  run: StructCommandManager['run'];   // its effects: commands, with the trigger's origin and depth (below)
  group: StructCommandManager['group'];
  report(issue: StructIssue): void;
}
```

- **Effects are commands**, run through the context: recorded, undone or not by their effect, refused by `when` as any
  run, the same in Node. A behavior never writes a model or the engine itself. Why: every change the plugin makes has
  one path, one log and one undo rule, whoever asked.
- **Triggers read `plugin.events` and `plugin.models` only**, plus the gesture and key streams the viewer forwards (a
  gesture or a key reaches the behaviors before its event: the event then says the command that ran). A behavior opens
  only the triggers it declared (`struct.behavior.undeclared-trigger` at register otherwise). Why: a host can read
  what a behavior listens to without reading its code, and a behavior is as headless as the plugin.
- **The origin of its runs** is the trigger's: a gesture's and a key's `person`; an event of a run, that run's origin
  (a load's, a command's); a state's, the origin of the run whose step changed it, and `host` only for a change made
  outside any run (the UI theme, a port). Never wider than what triggered it: a `safe` link run that changes a state
  cannot make a behavior run an unsafe command as `host`. Why: a file or a link cannot widen what a behavior may do or
  read (security.md, What an opened file may cause).
- **Delivery** is the events' (events.md): synchronous, after the plugin's own reaction. For each occurrence the
  behaviors get a pass first, in registration order, then the host's listeners. A run a behavior starts is queued or
  run beside by its effect like any other; a behavior's commit is its own undo step, never joined to the step that
  triggered it (that step is closed when the event fires).
- **Inside a group** (`commands.group`, commands.md), the occurrences of its runs reach the behaviors only when the
  group commits, in order, as from one run; a group that rolls back delivers them to no behavior (EC-391). Why: a
  behavior never acts on a change that was undone before it was seen, and a group's runs do not interleave with
  behaviors' runs.
- **A chain is bounded**: the depth travels in the run's scope, as the origin does (a behavior's run is one deeper
  than the run or occurrence that triggered it, through events and states alike); past `config.behaviors.maxDepth`
  (8) the chain stops with an issue naming the behaviors (EC-387).
- **Registered while its trigger has a value**: a `state` trigger runs once at register with the current value (a
  state replays: switching "background follows the UI" on applies it now); `event`, `gesture` and `key` triggers wait
  for the next occurrence (none has a current value: switching "frame the first load" on frames nothing until a load).

**`plugin.behaviors`**, typed helpers over the `behavior.*` commands, as `plugin.api` is over the rest:

```ts
interface StructBehaviors {
  list(): readonly BehaviorInfo[];                           // also plugin.models.behaviors, reactive
  register<P extends object>(behavior: StructBehavior<P>, params?: Partial<P>): Promise<StructResult>;
  update<K extends BehaviorId>(id: K, params: Partial<BehaviorParams<K>>): Promise<StructResult>;
  unregister(id: BehaviorId): Promise<StructResult>;
  enabled(id: BehaviorId): boolean;
  setEnabled(id: BehaviorId, on: boolean): Promise<StructResult>;
  reset(id?: BehaviorId): Promise<StructResult>;            // back to the composition's on/off and params
}
interface BehaviorInfo {
  id: string; label: string; description?: string; owner: string;   // the feature or extension, 'host' for a host's
  triggers: readonly BehaviorTrigger[];
  enabled: boolean; params: object; defaults: { enabled: boolean; params: object };
  state: 'on' | 'off' | 'failed'; issue?: StructIssue;    // failed: it threw and was unregistered (EC-382)
  last?: { command: string; outcome: StructResult };        // its last run's outcome
}
```

- **Each is a command** (`behavior.register`, `.update`, `.set-enabled`, `.unregister`, `.reset`, `.list`; commands.md):
  effect `view`, never undone, recorded. `behavior.register` takes the behavior itself (a host's code: never `safe`,
  never from a link or a session; its log line names the id).
- **Three layers**, last wins, as the keys' (commands.md, Keys): the composition's (the feature's defaults patched by
  `overrides[id]`), the host's (an `update` or `setEnabled` of origin `host` or `script`: held for the run, never
  kept), the person's (of origin `person`: kept as a preference, persistence.md, in the `settings` store under
  `behaviors.<id>`, the keys behavior's table in `keymap`; applied before the behavior's first register; never in a
  session). `reset` forgets the person's layer and returns to the host's. A kept value no longer valid for the params
  is dropped with `struct.settings.dropped` and the layer below used. Registering at run time is code, never kept.
- **Params merge**: an `update` and an override's `{ params }` merge into the params below, key by key; a table param
  (the bindings, the keys) merges by entry, and an entry's `null` removes what it maps to (the gesture runs nothing,
  the command has no key). Why: a host changes one binding without restating the matrix.
- **Off is not gone**: `setEnabled(id, false)` calls the handle's `unregister` and keeps the entry listed with its
  params; on again registers it with them. `unregister` removes the entry; its kept preference stays, unused, for the
  next start. `update` while off only stores the params.
- **Ids** follow the parts' rule (`<owner>.<kind>.<name>`, kind `behavior`): one namespace with features and commands,
  so an override names a behavior as it names any part. A duplicate fails: at creation `struct.compose.duplicate-id`
  naming both owners (EC-12), at run time `struct.behavior.duplicate-id`.
- **A model keeping itself true is not a behavior**: a derived model following its source (the scene from the engine's
  tree, the drawn state following the eyes, properties dropped with their structure, a store re-reading another tab's
  write, a focus cleared when its atoms are gone, the hover lighting every surface through the highlight channels, a
  streamed density following the region its node names: around the selection or the camera target, F-VOL-5, whose
  `view` param is the node's own and committed) runs no command a person could run and has no off switch: what it
  follows is already a setting of the node or the model. Nor is a rule of the runner (concurrency by effect,
  a commit stopping an animation first: `config.animation.stopOnCommit`, canvas.md), which must hold before a run, where
  a behavior only follows an occurrence. Why: switching either off would leave the plugin inconsistent, not behaving
  differently.

**Features over behaviors**: a feature is a bundle of models, commands and the behaviors it registers by default
(`StructFeature.behaviors`); the spec composes them, and the host's spec changes them by id.

```ts
// Overrides are typed by the ids the composition can have: the built-in features', commands' and behaviors' (the
// behavior table, which an extension extends as it does the command table). An unknown id does not compile.
type StructOverrides =
  & { [K in BehaviorId]?: null | StructBehavior<BehaviorParams<K>> | { enabled?: boolean; params?: Partial<BehaviorParams<K>> } }
  & { [K in BuiltInFeatureId]?: null | Partial<StructFeature> }
  & { [K in `${string}.command.${string}`]?: null | Partial<StructCommand> };

const plugin = await createStructPlugin({
  ...DefaultStructPluginSpec(),
  overrides: {
    'camera.behavior.frame-on-load': { params: { when: 'every-load' } },  // a patch of its defaults
    'focus.behavior.on-switch': null,                                     // removed: never registered, not listed
    'core.behavior.pointer-bindings': InspectOnClick,                     // replaced: same id, same params' type
  },
});
```

- **The composed list**: each feature's behaviors in the spec's order, then extensions', then a host's at run time;
  that order is the registration order every trigger delivers in. An override replaces in place.
- **`overrides[id]`**, as for places: `null` removes it (never registered, not listed: a host that wants it switchable
  patches `enabled: false` instead); a behavior with the same id replaces it, keeping its place and its params' type
  (other params are another behavior: a new id, the old one removed); `{ enabled?, params? }` patches its defaults (the
  person's kept preference applies over them). An id nobody registers fails creation (EC-221), except a lazy
  extension's, checked against its stub's `behaviors`.
- **An extension** lists its behaviors in `behaviors`, or registers them in `init` through its narrow context
  (`ctx.behaviors.register`: its own only, owner the extension); they are unregistered with it. A lazy extension's
  behaviors register when it loads; a trigger never loads it (only a command, a file, a session or a view does).
- **A feature's own code never reacts on its own**: `init` wires (settle sources, run guards, checkpoint levels, the
  bridge), and every reaction that runs a command is a behavior in its list. Why: the author's "the features could
  still be an abstraction over the behaviors"; a host sees, switches and replaces every reaction the same way.
- **`Feature.with(options)` and params apart**: options narrow what a feature has (formats, presets, types), fixed at
  creation; a behavior's params tune what it does, changed at run time.

**The default behaviors**: the built-in reactions, each designed where its feature is (the design named), its old
config item now its params. Each has a Configuration row in that design.

| Id | Trigger | Effect | Params (default) | On | Design |
|---|---|---|---|---|---|
| `camera.behavior.frame-on-load` | event `loaded`, a load that did not set the camera itself (a session, a MolViewSpec file with a camera) | `camera.frame` (everything) | `when`: `first-load` (into an empty scene), `every-load` | on | canvas.md |
| `scene.behavior.properties-on-load` | event `loaded`, each structure it made | `structure.compute-properties` | `properties`: none | off | scene-model.md |
| `focus.behavior.on-switch` | event `command`: an assembly, model or symmetry switch that changed something (its undo and redo too, by `history`) | `focus.set` with the cleared focus's target, re-resolved ("focus again") | none | off (the focus stays cleared: the model's) | scene-model.md |
| `particles.behavior.tiles-follow-camera` | state `camera`, each view's, at most once a frame | `particles.stream-tiles` (transient, unrecorded) | none | on | views.md |
| `look.behavior.background-follows-ui` | state `settings` (`uiTheme`) | `canvas.set-shown-background` (view: the color drawn over the look's own, never saved, no undo step) | `light`: white, `dark`: black | off | themes.md |
| `audio.behavior.stop-on-step` | event `snapshot`, `applied` (the snapshots feature's, once per step shown, whichever path showed it) | `audio.stop` while audio plays or loads | none | off | markdown.md |
| `annotation.behavior.offer-on-load` | event `loaded`, origin `person` | `annotation.offer` | none | on | formats.md |
| `core.behavior.keep-light` | event `history` (committed, undone, redone) | `session.keep-light` (`safe`, `view`: writes the restore slot only; the store debounces) | none | with `config.persist.keep.restore` | persistence.md |
| `snapshots.behavior.click-links` | gesture `canvas.click-link` (a click on a visual whose props link: `snapshotKey`, `markdownCommands`), plain, Interact mode | `snapshot.follow-link`: its step, else its link commands through the link table, each as `link` | none | on | markdown.md |
| `core.behavior.pointer-bindings` | gestures `*`: every surface, before the event | the table's command for the gesture, surface, modifiers and click mode | `table`: the interaction matrix | on | events.md |
| `core.behavior.keys` | keys `*`: every scope | the keymap's command for the key in the nearest scope | `table`: none over the commands' `shortcut`s | on | commands.md |

Why these defaults: each keeps what the designs agreed before behaviors (the old config item's default), so nothing a
person sees changes; only who can change it, and how, does. One behavior per table (bindings, keys), its params the
table, so a host's change is one `update`.

**A host's behavior, one replaced, one switched off** (the code mock):

```ts
declare module '../api/behaviors.js' {
  interface StructBehaviorTable {
    'host.behavior.focus-on-load': { target: string };   // typed `update` and `overrides` for the host's own id
  }
}

/** A host's behavior: after a load, focus a target (the ligand by default). Its effect is a command. */
export const FocusOnLoad: StructBehavior<{ target: string }> = {
  id: 'host.behavior.focus-on-load',
  label: 'Focus the ligand after a load',
  params: { target: PD.Text('ligand') },
  triggers: [{ event: 'loaded' }],
  register(ctx, params) {
    let target = params.target;
    ctx.event('loaded', (e) => {
      if (e.made.length) void ctx.run('focus.set', { target });
    });
    return { update: (p) => { target = p.target; }, unregister: () => {} };
  },
};

/** The click bindings replaced by id: a canvas click inspects, nothing else (same id, same params' type). */
export const InspectOnClick: StructBehavior<BehaviorParams<'core.behavior.pointer-bindings'>> = {
  id: 'core.behavior.pointer-bindings',
  label: 'A click inspects',
  params: { table: PD.Value<Bindings>({}) },
  triggers: [{ gesture: 'canvas.click' }],
  explain: () => [{ trigger: 'canvas.click', label: 'Inspect' }], // what Help lists for a click
  register(ctx) {
    ctx.gesture('canvas.click', (g) => {
      if (g.gesture !== 'click' || !g.target) return undefined;
      void ctx.run('my-ext.inspect', { target: g.target });
      return 'my-ext.inspect';
    });
    return { update: () => {}, unregister: () => {} };
  },
};

export async function exampleBehaviors() {
  const plugin = await createStructPlugin({
    ...DefaultStructPluginSpec(),
    overrides: {
      'camera.behavior.frame-on-load': { params: { when: 'every-load' } }, // merged into its defaults
      'focus.behavior.on-switch': null, // removed: never registered, not listed
      'core.behavior.pointer-bindings': InspectOnClick, // replaced in its place
      // @ts-expect-error an unknown id does not compile: overrides are typed by the ids the composition can have.
      'camera.behavior.frame-on-laod': null,
    },
  });

  // A host adds one at run time (owner `host`, listed in Settings › Behaviors), then tunes it.
  await plugin.behaviors.register(FocusOnLoad);
  await plugin.behaviors.update('host.behavior.focus-on-load', { target: 'resn HEM' });

  // Switched off at run time: still listed, its params kept; the person's choice is kept as a preference.
  if (plugin.behaviors.enabled('camera.behavior.frame-on-load'))
    await plugin.behaviors.setEnabled('camera.behavior.frame-on-load', false);

  // A key remap is an update of the keys behavior's table, merged by entry (origin `host`: held for the run only).
  // A person's remap from Help is the same update with origin `person`, kept as a preference.
  await plugin.behaviors.update('core.behavior.keys', { table: { 'camera.reset': 'home' } });

  // @ts-expect-error a behavior's params are typed: `when` is 'first-load' or 'every-load'.
  await plugin.behaviors.update('camera.behavior.frame-on-load', { when: 'never' });

  // What failed, as a host's own list reads it.
  return plugin.models.behaviors.subscribe((list) => console.log(list.filter((b) => b.state === 'failed')));
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/composition.ts`, against
`@molstar/struct-plugin` (its `behaviors/types` subpath).

### Lazy features and extensions

- **A stub is enough to compose** (F-COMPOSE-5): its commands are listed in the menu (greyed until loaded only if
  `when` needs the code), keys bind to them, files with its extensions are routed to it, session kinds it owns are
  known.
- **First use loads it**: a run of one of its commands, a file it owns, a session naming its kinds (EC-54, EC-140), a
  view of its tab. The load is a task in the status column; when it lands, what it brings is checked against the stub
  (a command or kind it did not declare fails the load), then the call that triggered it is replayed.
- **A failed load is all or nothing** (EC-220): the stub stays, the call returns `failed` with "`<id>` could not
  load: <message>", a later call retries; a chunk that 404s after a deploy says "A newer version is available:
  reload".
- `preload: true` loads it after `ready`, idle.

### The default and the minimal spec

```ts
export function DefaultStructPluginSpec(): StructPluginSpec {
  return {
    features: [
      Core, Session, Data, Scene, Structure, Component, Representation, Look, Annotation, Selection, Focus, Camera,
      Measurement, Superposition, Trajectory, Volume, Particles, Shape, StateTree, Clipping, Move, Animation,
      Snapshots, Export, Mvs, LazySequence,
    ],
    extensions: [],
    config: DefaultStructPluginConfig(),
  };
}

// Loads mmCIF and BinaryCIF (one format entry), two presets, no extension, no sequence view, no snapshots, no
// measurements; targets read MolScript only (the default composition adds PyMOL, VMD and Jmol, PyMOL the default:
// selection.md). The stock values are the root's (`MmcifFormat`, `CartoonRepr`, `BallAndStickRepr`, the presets);
// formats and representation types are engine registry entries; presets go through `Look`.
export function MinimalStructPluginSpec(): StructPluginSpec {
  return {
    features: [
      Core,                                                   // the target reader with MolScript
      Session,                                                // save, open, clear: the minimal plugin saves a session
      Data.with({ formats: [MmcifFormat] }),                 // MmcifFormat reads BinaryCIF too
      Scene,
      Structure,
      Look.with({ presets: [PolymerCartoonPreset, AtomicDetailPreset] }),
      Component,                                              // Representation draws components: it depends on it
      Representation.with({ types: [CartoonRepr, BallAndStickRepr] }),
      Canvas.with({ parts: [AntialiasingPart, MultiSamplePart] }), // smooth edges, no other effect
      Camera,                                                 // depends on the canvas feature
    ],
  };
}
```

- **`Session` is a feature of its own**, after Core in both specs (Core: the context, commands, history, log, tasks,
  the target reader): its commands, `models.session` and its lazily loaded save and open are one part a composition
  names as it names every other, and Core stays the part no plugin can leave out.
- **A feature's transformers are `session.transformers`**: they are listed only for the session language (each a kind
  of the `data` level, beside the feature's kinds and v5 translators); registering them in the engine is
  `engine.registry`'s. Why: one place says what a feature brings to a session, and a top-level list read as engine
  registration.
- **`Feature.with(options)`** returns a new feature narrowed by its own options (formats, presets, representation
  types); a feature's options are its PD params, checked.
- The minimal plugin draws a structure, runs its commands, undoes and saves a session of what it has; a session
  naming kinds it lacks opens with placeholders and warnings (EC-141).

### The viewer spec

```ts
interface StructViewerSpec {
  layout?: { mode?: 'auto' | 'desktop' | 'compact' | 'embedded'; start?: string; tabs?: Record<string, { dock?: string }> };
  theme?: 'light' | 'dark' | 'auto';
  splash?: boolean;                   // the glass empty mark (the only splash); the URL's `splash=off` its only value
  places: PlaceContribution[];        // the one list of contributions: the built-ins' parts and extensions' (below)
  tabs?: PlaceOrder;                  // which `rail-tab` entries show, in order: Home, Scene, Selection, Snapshots, '...'; History, Settings, Help
  cards?: PlaceOrder;                 // which `card` entries: Export, Canvas, Story, Animation, '...'
  toolbar?: PlaceOrder;               // which `canvas-toolbar` entries: the pill's items, '...'
  // PlaceOrder = readonly string[]: ids; '...' every entry not named, in the places' order; omitted, ['...']
  editors: EditorContribution[];      // the one editor registry: by command, provider, field format, param type (commands.md)
  extensions?: (StructViewerExtension | LazyStructViewerExtension)[];
  overrides?: Record<string, null | object>;       // by part id
}
```

- **Closed places**: one list, the places of [extensions.md](extensions.md) (The places), each a contract with an
  `id`, spelled once (`place: 'home-import'`). The viewer spec's `places` holds the built-ins' parts, an extension's viewer
  part its own, in the same entries: the default UI has no place a custom one lacks. **Tabs, cards and toolbar items**
  are entries too (`rail-tab`, `card`, `canvas-toolbar`), added by an extension like any other (a console tab, a
  conditional tab shown only while its data is loaded, EC-209, a plot card).
- **One list of contributions, three lists of ids** (GATE 1, the author, 2026-11-25): `tabs`, `cards` and `toolbar`
  say which entries of their place show and in what order, by id; `'...'` stands for every entry not named, in the
  places' order, so an extension's tab shows without the host naming it; omitted, `['...']`. Every other place takes
  the built-ins, then extensions' by order. Why: the rail, the cards and the pill are laid out by order and a host
  rearranges them; a row or a section follows its context. A list holds at most one `'...'`. An id no entry has fails
  creation (EC-221), except an id an override removes (`null` wins over a listing: the id is skipped, no error) and a
  page-only part when headless (EC-242), both skipped; a lazy extension's id is checked against its stub. Why closed:
  the default UI stays laid out by us; an extension never places a button where nothing expects one.
- **Parts have ids** `<owner>.<kind>.<name>` (`core.tab.selection`, `anvil.row.membrane`); `overrides` removes
  (`null`) or patches any by id; an override of an id nobody registers fails creation naming it (EC-221), except a
  part of a lazy extension, checked against its stub.
- **Every view takes the plugin** and reads its models, runs its commands; none reaches the engine. The shell's own
  navigation is commands too: a rail press, Back, Pop out and Dock run `view.*` ([commands.md](commands.md)), so a
  host's own rail does the same.
- **Layout modes**: `auto` is desktop or compact by width (`viewerSpec.layout.compactBelowPx`); `embedded` is only
  the host's option (or the app's URL option), never picked by size.

### A custom UI

A host writes its own panel over the plugin with any framework; the default viewer is optional, or partly replaced by
overrides.

```ts
export async function exampleCustomUi() {
  const plugin = await createStructPlugin(MinimalStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(myCanvasElement)); // a StructView ('main'), before the first load

  // The host's own list of structures with eyes, no @molstar/struct-viewer.
  const list = document.getElementById('structures');
  plugin.models.scene.roots.subscribe((roots) => {
    const structures = roots.filter((n) => n.kind === 'structure');
    list?.replaceChildren(
      ...structures.map((s) => {
        const row = document.createElement('label');
        const eye = Object.assign(document.createElement('input'), { type: 'checkbox', checked: s.visible });
        eye.onchange = () => plugin.commands.run('scene.set-visibility', { node: s.id, visible: eye.checked });
        row.append(eye, s.label);
        return row;
      }),
    );
  });
  await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });

  // Or keep the default viewer: two parts removed, a host tab added to the one list and shown after Scene.
  const defaults = DefaultStructViewerSpec();
  await createStructViewer(plugin, el, {
    ...defaults,
    overrides: { 'core.tab.snapshots': null, 'core.toolbar.xr': null },
    places: [
      ...defaults.places,
      { place: 'rail-tab', id: 'host.tab.notes', label: 'Notes', icon: 'pencil', view: domView(NotesView) },
    ],
    tabs: ['core.tab.home', 'core.tab.scene', 'host.tab.notes', '...'], // which show, in what order; '...' the rest
  });
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/composition.ts`, with the
examples above.

### Sessions and what is composed

- A session's node kinds are namespaced by their owner (a feature or an extension id, [session.md](session.md)).
  Opening one: kinds of a lazy owner load it first (EC-140); kinds no composed owner declares become placeholders,
  the session opens with a warning counting them and naming the owners missing (EC-141); a session where nothing can
  be made fails, the scene unchanged (EC-142).
- Saving writes only what the composition has; a placeholder is written back unchanged, so a session opened in a
  minimal plugin and saved again loses nothing.

### Several plugins on one page

- Each plugin has its own engine, command manager, keymap, languages, models (F-API-7, EC-240); the engine's few
  process-wide parts are listed in plugin-context.md (Lifetime). Keys go to the viewer that holds the focus (the
  viewer's key scoping).
- **A persistence key** (preferences, kept layout, light restore) is per plugin; a second plugin with a key in use is
  refused at creation, and creating two at once cannot both take it.
- Live graphics contexts are bounded per page; one out of view is released and restored when seen again (the
  viewer's, EC-247).

### Creation and disposal

1. Check the spec (ids, dependencies, options, overrides of the plugin's parts).
2. Compose the engine spec: base → features (in order) → extensions → `finalize`; conflicting registry entries fail
   naming each.
3. Create the engine (headless; no canvas until one is attached).
4. Make the models, then the commands; activate extensions (lazy ones as stubs).
5. `ready`; the plugin settles.
6. The viewer (page only): mount the stage and the canvas, the shell, the views; check the viewer's overrides and the
   keybindings; `ready`.

Disposal runs it backwards. A creation that fails half way disposes what it made (the persistence key freed, the shell
removed) before it rejects (EC-241).

### Tests share one composition

- **`testStructPlugin(options?)`** (`@molstar/struct-plugin/testing`): the minimal spec plus what a test names,
  Node-safe ports, a fixture asset manager that never reaches the network, a manual clock; every package's tests and
  every extension's use it, never a hand-built plugin.
- **One plugin per test file in the quick lane**: headless twins and command tests in a file share one plugin made in
  `beforeAll`, reset between tests by `session.clear` (one command, no rebuild); a test that needs a fresh plugin says
  why. Why: a plugin per test is slow by waste (root `AGENTS.md`, Tests).
- **The app's composition is tested**: `apps/struct-viewer/src/compose.ts` exports the plugin spec, the options and the
  viewer spec the page uses; a medium-lane test creates them headless (the viewer with jsdom), loads a fixture, and
  checks every extension's stub against its loaded extension; a smoke test runs the built app in a browser (heavy).

### The app: the composition root

```ts
// --- apps/struct-viewer/src/index.ts (the spec, options and viewer spec come from compose.ts, tested headless) ---

declare function readUrlOptions(search: string): {
  config: StructPluginConfigPatch;
  ui: { embedded: boolean; restore: boolean };
};
declare function runUrlLoads(plugin: Awaited<ReturnType<typeof createStructPlugin>>, search: string): Promise<boolean>;
declare const AnvilStructExtension: StructExtension;
declare const AssemblySymmetryStructExtension: StructExtension;
declare const InteractionsStructExtension: StructExtension;
declare const WwpdbStructExtension: StructExtension;
declare const PdbeStructExtension: StructExtension;
declare const RcsbStructExtension: StructExtension;
declare const BondOrdersStructExtension: StructExtension;
declare const GeoExportStructExtension: StructExtension;
declare const ModelExportStructExtension: StructExtension;
declare const ZenodoStructExtension: StructExtension;
declare const SbNcbrStructExtension: StructExtension;
declare const G3dStructExtension: StructExtension;
declare const CommandLanguageStructExtensionStub: LazyStructExtension;
declare const ModelArchiveStructExtensionStub: LazyStructExtension;
declare const VolsegStructExtensionStub: LazyStructExtension;
declare const KinemageStructExtensionStub: LazyStructExtension;
declare const VideoExportStructExtensionStub: LazyStructExtension;

export async function exampleApp() {
  const urlOptions = readUrlOptions(location.search); // F-URL-2, F-URL-3: invalid values ignored, logged once
  const plugin = await createStructPlugin(
    {
      ...DefaultStructPluginSpec(),
      extensions: [
        AnvilStructExtension,
        AssemblySymmetryStructExtension,
        InteractionsStructExtension,
        WwpdbStructExtension,
        PdbeStructExtension,
        RcsbStructExtension,
        BondOrdersStructExtension,
        GeoExportStructExtension,
        ModelExportStructExtension,
        ZenodoStructExtension,
        SbNcbrStructExtension,
        G3dStructExtension,
        // the five lazy ones (large bundles; extensions.md), measured in the extension host's slice:
        lazy(CommandLanguageStructExtensionStub),
        lazy(ModelArchiveStructExtensionStub),
        lazy(VolsegStructExtensionStub),
        lazy(KinemageStructExtensionStub),
        lazy(VideoExportStructExtensionStub),
      ],
      config: { ...DefaultStructPluginConfig(), ...urlOptions.config },
    },
    {
      ...domPorts(), // the DOM clock, download, canvas host, media player and key scoping
      storage: browserStorage(), // the app keeps settings, keymap, layout; the library does not
      persistKey: 'struct-viewer',
    },
  );
  const app = document.getElementById('app');
  if (!app) return;
  const viewer = await createStructViewer(plugin, app, {
    ...DefaultStructViewerSpec(),
    extensions: DefaultStructViewerExtensions(), // the viewer parts of the same extensions, lazy
    layout: { mode: urlOptions.ui.embedded ? 'embedded' : 'auto' },
  });
  const loadedFromUrl = await runUrlLoads(plugin, location.search); // F-URL-1: after ready, in a fixed order, origin 'url'
  if (!loadedFromUrl && urlOptions.ui.restore) await plugin.commands.run('session.restore-light');
  (window as unknown as { molstar: object }).molstar = { plugin, viewer };
}
```

- The app is a composition, never a place for features: anything it does a host can do with the same calls.
- **The custom element** `<struct-viewer>` (F-API-6, `@molstar/struct-viewer/element`, built: viewer › Hosts): the
  default composition (the app's `defineElement()` its own), a `spec` property (`{ plugin, viewer }`), the app's URL
  parameters as attributes (`pdb`, `url`, `theme`, `hide-controls`, …), a `ready` promise and `error` event; a changed
  spec remakes it, moving it in the page keeps it (EC-245).

## Defaults

What is drawn is the default viewer's ([views.md](views.md)); composition adds no part of its own. The default
composition is the app; with no viewer spec, `createStructViewer` uses `DefaultStructViewerSpec()`.

**Mock** (retired with the fake plugin, slice-2): the same plugin under three compositions side by side: the default
viewer, the minimal plugin with the default viewer (fewer tabs, no extension rows), and a host's custom panel over the
headless plugin (the code above); the built compositions are `Viewer/Viewer` (Default, Embedded) and the app. **Precedent**: Seq\*'s viewer composition.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `features` | `DefaultStructPluginSpec().features` | everything built in | `MinimalStructPluginSpec()` |
| `extensions` | none in the library; the app's list in the app | the library promises nothing an app did not compose | — |
| `config` | `DefaultStructPluginConfig()`: every `config.<area>.<item>` row of the drafts | read by creation, the URL and Settings alike | a host's patch |
| `options.assets` | a new `DefaultAssetManager` per plugin, disposed with it | one cache, one place for network options | a host's manager, shared with `disposeWithPlugin: false` |
| `options.storage` | in memory for the run | a library keeps nothing unless asked | `browserStorage()` (the app's), a host's store |
| `options.clock`, `options.files`, `options.canvas`, `options.media` | Node-safe: a manual clock, bytes returned, no canvas, no media (`audio.*` unsupported) | the plugin is headless | `domPorts()` (`@molstar/struct-viewer`) |
| `viewerSpec.layout.mode` | `auto` (desktop or compact by width, below `viewerSpec.layout.compactBelowPx`) | one layout for any width; embedding is the host's decision, not the width's | `desktop`, `compact`, `embedded` (the host's option only) |
| `viewerSpec.splash` | on (the glass mark) | the only splash | off (the URL's `splash=off`) |
| the app's lazy extensions | the five with large bundles: command language, Model Archive, volume and segmentation, kinemage, video export | parity with a small first load | any extension eager or lazy (`lazy(stub)` in the app's list) |
| `LazyStructExtension.preload` | off | a chunk is loaded when used | on, per extension |
| `config.behaviors.maxDepth` | 8 runs deep from one occurrence | a behavior whose runs trigger behaviors stops before it loops | a host's |
| a behavior's on/off and params | its feature's defaults, patched by `overrides[id]`, then the person's kept preference | the composition decides, the person adjusts | `plugin.behaviors.setEnabled`, `.update` at run time |

## Rejected alternatives

- **One spec for plugin and UI**: a headless host would carry the UI's entries and imports.
- **Features registered by name in a global registry**: two plugins on a page would share it; a spec would not say
  what it contains.
- **Open slots** (an extension places a view anywhere by a selector): the default UI could not be laid out or tested.
- **The engine on the public surface**: hosts would depend on it and it could never be replaced
  ([plugin-context.md](plugin-context.md)).
- **A removable `core`**: every feature needs the context, commands, history and the target reader; a spec without
  it could make nothing.
- **`<molstar-viewer>` as the element's name**: kept for a later umbrella element over every module's viewer.
- **A session switching behaviors** (the author, 2026-11-25, B-8; a scripted show that needs frame-on-load off): a file would change what the
  plugin does on its own for every later load. What a show needs is data on the load, the snapshot or the MolViewSpec
  file (a camera it sets, `LoadEvent.camera`), never the session's behaviors.
- **Behaviors as config items in features** (the drafts before 2026-11-25): a host could tune each, but not add its
  own, list them, switch one at run time or replace one (the author: "not hardcoded features").

## Consequences

- Each built-in feature is its own module and export of `@molstar/struct-plugin`; each view module of
  `@molstar/struct-viewer` imports only the plugin's public surface (a lint rule).
- Each extension package gains `src/struct-plugin.ts` and `src/struct-viewer.tsx` entries in place of today's viewer
  entries ([extensions.md](extensions.md)).
- Each built-in feature's reactions are behaviors in its `behaviors` list; `init` keeps only wiring (Behaviors).
- Tests (Tests share one composition): the minimal and default compositions created headless, every feature left
  out once (the rest still creates), every default behavior switched off once and replaced once (the rest works),
  every lazy stub checked against its loaded extension, a session saved by the default opened by the minimal and saved
  again unchanged, the app's `compose.ts`.
- Edge cases covered: EC-11, EC-12, EC-54, EC-57, EC-140…142, EC-202, EC-209, EC-220…222, EC-240…245, EC-382…391
  (Behaviors).

## Tensions

- **Feature granularity**: one feature per area (about 25) keeps the minimal plugin small; finer (per representation
  type, per format) is done by `Feature.with(options)`, not by more features.
- **Extensions that have no UI today** need only a plugin part; every planned extension is in the first version, those
  with no UI today in a late slice of their own ([extensions.md](extensions.md)).
- **Closed places vs an extension's need**: a new place is a change of the viewer's spec, asked for by an extension's
  design, not added by the extension.
- **Behaviors, decided** (the author, 2026-11-25, the behaviors sheet: "As recommended"):
  - B-1: the session's `behaviors` level holds the engine's behaviors only; a v5 session's bindings are dropped with
    one issue (session.md): a session never switches the person's behaviors.
  - B-2: `overrides` keys are a closed set (built-in feature ids, `*.command.*`, the behavior ids); an unknown key
    fails creation and does not compile.
  - B-3: a commit stopping an animation (`config.animation.stopOnCommit`) stays a rule of the runner: it acts before
    the commit lands, where a behavior only follows an occurrence.
  - B-4: the background following the UI theme is a `view` effect (`canvas.set-shown-background`, themes.md): no
    undo step for an OS theme flip; off by default.
  - B-5: a host's gesture behavior runs beside the bindings, both run, the conflict reported (EC-383); a host that
    wants a click to do only its own thing replaces the bindings behavior. Keys: the first taker in the nearest scope
    wins, the shadowed one reported.
  - B-6: `models.settings.uiTheme` is added; the viewer writes it, a host may; headless it is `light`.
  - B-7: no click remapping in Help in v6: a person remaps keys; clicks are a host's (the bindings behavior's params).
    Help lists what each gesture does from the active gesture behaviors' `explain`.
  - B-8: a scripted show that needs a behavior off does it through data (Rejected alternatives: a session switching
    behaviors).

## Self-check

The claim: everything is composable, and our UI has no more than a custom one. Negated: some part of the default UI
needs something the plugin does not expose (the engine, an internal model). The negated world would show as a view
importing beyond the public surface; the lint rule and a custom-UI story built only on the public surface are the
check. Built: nothing yet; planned for the first slice (the minimal composition and the custom-UI story).

## In the specs

| Decision | Where |
|---|---|
| The plugin spec, features, extensions, lazy stubs | plugin/architecture › Composition |
| Dependencies, ids, overrides of plugin parts | plugin/architecture › Composition › Parts |
| Behaviors: the contract, triggers, origin, delivery, `plugin.behaviors`, preferences | plugin/architecture › Behaviors |
| Creation and disposal order | plugin/architecture › Lifecycle |
| Several plugins on a page, persistence keys | plugin/architecture › Lifecycle › Several plugins |
| The viewer spec, the closed places, viewer parts | viewer/frame › Composition |
| The custom element | viewer › Element |
| The app as the composition root | design-only: the app has no spec; its README says what it composes |
