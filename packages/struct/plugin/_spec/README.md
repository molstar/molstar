# Struct\* plugin: the specification

`@molstar/struct-plugin`: the headless plugin over the Mol\* plugin engine (`PluginContext` of `@molstar/plugin`). This
spec is the rules the code relies on and why; code comments cite its sections (`plugin › Settle`). The code is the truth
for how. Every section a design names has its heading here; a section its area has not built yet says whose it is.

## The plugin

- **One object, `StructPlugin`** (`createStructPlugin`, `src/plugin.ts`): `spec`, `config`, `commands`, `api`,
  `behaviors` (plugin › Behaviors), `models`, `issues`, `settle`, `views`, `attachCanvas`, `detachCanvas`, `dispose`;
  the areas add theirs (`events`, `targets`, `on`, `runTask`, `extensions`: plugin › Extensions). A `StructView` is its
  `id`, `size`, `camera` (plugin › Canvas › Camera), `canvas` (its look) and `image()` (plugin › Canvas › Image).
  Nothing public returns or accepts the engine, a cell, an rxjs observable or an immutable.js value; the
  implementation's internals (`host`, `runner`, `log`) are the plugin's own modules' and its tests'.
- **Entries**: `@molstar/struct-plugin` (the root, `src/index.ts`: plugin › The plugin › Names),
  `@molstar/struct-plugin/default` (`src/default.ts`: the default spec and every built-in feature),
  `@molstar/struct-plugin/loci` (`toLoci`), `@molstar/struct-plugin/session-io` (`sessionCodecs`, `translateV5`),
  `@molstar/struct-plugin/testing` (Node: `testStructPlugin`, `fixtureAssets`, `manualClock`),
  `@molstar/struct-plugin/testing-canvas` (a view with no GPU: `standInCanvasHost`, `fakeImagePass`),
  `@molstar/struct-plugin/commands/menu` (`createStructMenu`: the command menu's model, plugin › Commands › Menu), and,
  from `@molstar/plugin-headless`, `headless-canvas-host` (`headlessCanvasHost`: Node's renderer, apart so a browser
  bundle never resolves the native modules; the port's types, `CanvasHost`, are that package's `canvas-host`,
  re-exported from the root as `attachCanvas`'s parameter). A host imports these entries only; the other `./*` subpaths
  are the package's own modules, no contract. Why: the root is what a minimal host bundles, so what only the default
  spec, a converter or a host speaking `@molstar/model` needs is an entry of its own (the root measured:
  `plugin, minimal`, plugin › Performance).

### Names

Every name a host writes, by entry: what it is, where it lives (`src/`), a type (T) or a value (V). The root carries the
minimal spec's features and no default-only one, nor a module whose `declare module` rows add a default-only feature's
models or commands (`src/_test/api-root.ts` probes both, `tsc -b`); a name a host needs joins this sheet and its entry
together.

| Name                                                                                                                                                                                                                                                 | What                                                                                                                                                          | Where                                                                  |      |
| ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------- | ---- |
| **`@molstar/struct-plugin`**                                                                                                                                                                                                                         |                                                                                                                                                               |                                                                        |      |
| `createStructPlugin`, `StructPlugin`, `StructPluginOptions`, `StructView`                                                                                                                                                                            | the plugin, its options (ports), a view                                                                                                                       | `plugin.ts`                                                            | V, T |
| `StructIcons`, `StructIconName`, `registerStructIcons`                                                                                                                                                                                               | Struct\*'s named glyphs, registered with ui's `Icon` (Commands › Icons)                                                                                       | `commands/icons.ts`                                                    | V, T |
| `StructLabelWords`, `addStructLabelWords`                                                                                                                                                                                                            | Struct\*'s words in labels, added to ui's label rule (Commands › Label words)                                                                                 | `commands/label-words.ts`                                              | V    |
| `MinimalStructPluginSpec`                                                                                                                                                                                                                            | the minimal spec, a fresh value                                                                                                                               | `spec-minimal.ts`                                                      | V    |
| `Core`, `Security`, `Settings`, `Data`, `Scene`, `Structure`, `Component`, `Representation`, `Canvas`, `Camera`, `Export`, `Session`, `Look`, `DataLoads`                                                                                            | the minimal spec's features (`Data`, `Representation`, `Look` with `.with`)                                                                                   | `features/*/index.ts`, `session/index.ts`                              | V    |
| `DataOptions`, `RepresentationOptions`, `LookOptions`                                                                                                                                                                                                | what `Data.with` (`formats`), `Representation.with` (`types`), `Look.with` (`wrapped`, `presets`) take                                                        | `features/{data,representation,look}/index.ts`                         | T    |
| `StructPluginSpec`, `StructFeature`, `StructExtension`, `LazyStructExtension`, `BuiltInFeature`, `BuiltInFeatureId`, `StructOverrides`, `FeatureDisposal`, `StructFeatureContext`, `StructExtensionContext`, `StructAssetsContext`                   | the spec and its parts                                                                                                                                        | `spec.ts`                                                              | T    |
| `lazy`, `featureWithOptions`                                                                                                                                                                                                                         | a lazy part's stub in a list; a built-in with options                                                                                                         | `spec.ts`                                                              | V    |
| `PluginRegistryEntry`                                                                                                                                                                                                                                | an engine registry entry: a format, a representation type (`@molstar/plugin/spec`'s)                                                                          | re-exported                                                            | T    |
| `MmcifFormat`                                                                                                                                                                                                                                        | the mmCIF format entry (reads BinaryCIF too), `Data`'s default                                                                                                | `@molstar/plugin`                                                      | V    |
| `CartoonRepr`, `BallAndStickRepr`, `SpacefillRepr`                                                                                                                                                                                                   | representation type entries, `Representation`'s default                                                                                                       | `@molstar/plugin`                                                      | V    |
| `StructPreset`, `PresetResult`, `StructureFacts`, `CommonPresetParams`, `CommonPresetValues`, `AutoRule`                                                                                                                                             | a pure preset and what it reads                                                                                                                               | `features/look/presets.ts`                                             | T, V |
| `component`, `repr`                                                                                                                                                                                                                                  | a preset's nodes: a component of a query, a representation (`color`, `colorParams.carbon`, `typeParams`)                                                      | `features/look/presets.ts`                                             | V    |
| `EmptyPreset`, `PolymerCartoonPreset`, `PolymerAndLigandPreset`, `AtomicDetailPreset`, `PurePresets`, `autoPreset`                                                                                                                                   | the stock presets, their list, the auto rule's preset                                                                                                         | `features/look/presets.ts`                                             | V    |
| `StructBehavior`, `StructBehaviorContext`, `StructBehaviors`, `BehaviorInfo`, `BehaviorTrigger`, `BehaviorId`, `BehaviorParams`, `BehaviorOverride`, `Bindings`, `KeyTable`, `StructBehaviorTable`, `StructEventTable`, `StructEventKind`, `EventOf` | a behavior, its table and params, the occurrences it hears                                                                                                    | `behaviors/types.ts`                                                   | T    |
| `Ref`, `SceneKind`, `SceneModel`, `SceneNode`, `SceneNodeKind`, `CellView`                                                                                                                                                                           | a scene node's id, a kind an extension adds, the scene's read side                                                                                            | `models/scene-types.ts`                                                | T    |
| `SessionKind`, `V5Translator`, `V5TranslatorContext`, `V5Cell`, `SessionLevel`, `SessionNode`, `SavedFile`, `SessionOpenReport`                                                                                                                      | a session kind, a v5 translator, a save's and an open's results                                                                                               | `session/types.ts`                                                     | T    |
| `AssetManagerProvider`, `AssetReadSeam`, `StructClock`, `StructStorage`, `StructFile`, `StructFileSink`, `CanvasHost`, `StructMedia*`                                                                                                                | the ports (`manualClock` is `/testing`'s)                                                                                                                     | `engine/ports.ts`, `@molstar/plugin-headless/canvas-host`              | T    |
| `memoryStorage`, `bytesFileSink`                                                                                                                                                                                                                     | the headless ports                                                                                                                                            | `engine/ports.ts`                                                      | V    |
| `StructSecurityPolicy`, `HostSecurityDefaults`                                                                                                                                                                                                       | a read policy, one per origin: what `config.security` takes                                                                                                   | `security/policy.ts`                                                   | T    |
| `ImageSizePreset`, `ImageRequest`, `ImageResult`, `ExportPlan`                                                                                                                                                                                       | an image's request and result (`view.image`, `export.image`)                                                                                                  | `features/export/plan.ts`                                              | T    |
| `StructFormat`, `LoadAction`, `LoadEvent`, `LoadResult`                                                                                                                                                                                              | a format an extension reads, a load action, a load's event and result                                                                                         | `load/types.ts`                                                        | T    |
| `LinkCommand`                                                                                                                                                                                                                                        | a step's on-load or a link's command                                                                                                                          | `features/snapshots/links.ts`                                          | T    |
| `StructCommand`, `defineCommands`, `StructCommandTable`, `StructModels`, `StructApi`, `StructOrigin`, `RunScope`, …                                                                                                                                  | the commands, their table, the typed API (as exported)                                                                                                        | `commands/*`                                                           | T, V |
| `DefaultStructPluginConfig`, `applyConfigPatch`, `StructPluginConfig`, `StructPluginConfigPatch`                                                                                                                                                     | the config                                                                                                                                                    | `config.ts`                                                            | V, T |
| `StructCodeCatalog`, `codedError`, `isCodedError`, `StructCode`, `StructIssue`, …                                                                                                                                                                    | the codes, errors and the log's entries                                                                                                                       | `reporting/*`                                                          | V, T |
| `ScenePick`, `ScenePickArgs`, `SavedView`                                                                                                                                                                                                            | what `scene.pick` takes and answers; a named view (`camera.save-view`, `models.savedViews`)                                                                   | `features/scene/pick.ts`, `features/camera/model.ts`                   | T    |
| `SceneNodeParams`, `sceneDisplayLabels`                                                                                                                                                                                                              | what `scene.read-node` answers; a view's labels of siblings ("1CBS (2)")                                                                                      | `features/scene/read-node.ts`, `models/scene-labels.ts`                | T, V |
| `StructTool`, `ActiveTool`, `ToolRun`, `ToolLevel`                                                                                                                                                                                                   | a tool a part declares (`StructFeature.tools`), the one on (`models.tool`), what it runs, its picks' level                                                    | `features/tools/tool.ts`                                               | T    |
| `LookParams`, `LookValues`                                                                                                                                                                                                                           | the look's params and values (`look.set`; drawn by the one form: Scene's Component options)                                                                   | `features/look/look-defaults.ts`                                       | V, T |
| `Target`, `TargetInput`, `ResolvedTarget`, `TargetReader`, `LabelProvider`, `StructEvents`, the models' types                                                                                                                                        | targets, labels, events, the areas' models (as exported)                                                                                                      | `selection/*`, `events/*`, `models/*`                                  | T    |
| **`/default`**                                                                                                                                                                                                                                       |                                                                                                                                                               |                                                                        |      |
| `DefaultStructPluginSpec`                                                                                                                                                                                                                            | the default spec, a fresh value                                                                                                                               | `spec-default.ts`                                                      | V    |
| `Focus`, `Hover`, `Keys`, `Measurement`, `QueryLanguages`, `Selection`, `Snapshots`, `Audio`, `Mvs`, `Trajectory`, `Sequence`, `Volume`, `Particles`, `Shape`, `Clipping`, `Move`, `Superposition`, `StateTree`                                      | the optional features (`Move` is in the default list, none of it in the minimal), and the minimal ones again                                                  | `features/*/index.ts`                                                  | V    |
| `SnapshotEvent`, `SnapshotStep`, `FocusOptions`, `StructFocusModel`, `AudioModel`, `AudioPlayState`, `LoadSvsArgs`, `StructSequenceModel`                                                                                                            | the optional features' types: their `declare module` rows add models and commands a minimal plugin lacks, so never the root's                                 | `features/*/index.ts`                                                  | T    |
| `MeasureKind`, `MeasureTool`, `MeasurementInfo`, `MeasurePoint`, `MeasureStyle`, `MoveInfo`, `MoveKind`, `MovePlacement`, `MovePose`, `SequenceBand`, `SequenceChain`, `SequenceChains`, `SequenceStyle`, `BandTracks`                               | `measurement.add`'s kinds, the measure tool, `measurement.list`'s rows, `move.list`'s and `move.pose`'s; the sequence band's settings and its built-in tracks | `features/measurement/tool.ts`, `read.ts`, `features/sequence/band.ts` | T, V |
| `readLink`, `LinkReading`, `LinkContext`                                                                                                                                                                                                             | a link's `href` read through the link table, judged                                                                                                           | `features/snapshots/links.ts`                                          | V, T |
| **`/loci`**                                                                                                                                                                                                                                          |                                                                                                                                                               |                                                                        |      |
| `toLoci(plugin, resolved)`                                                                                                                                                                                                                           | a resolved target's atoms as the engine's `StructureElement.Loci`, by structure                                                                               | `loci.ts`                                                              | V    |
| **`/session-io`**                                                                                                                                                                                                                                    |                                                                                                                                                               |                                                                        |      |
| `sessionCodecs`, `translateV5`                                                                                                                                                                                                                       | a session's codecs; a v5 state translated headless                                                                                                            | `session/codecs.ts`, `session/v5.ts`                                   | V    |

- **Extending a table** (`StructCommandTable`, `StructModels`, `StructBehaviorTable`, `StructEventTable`) is a
  `declare module '@molstar/struct-plugin'`: the root re-exports the interfaces, and TypeScript merges through it.

## Packages

- **What it imports**: `@molstar/core`, `model`, `graphics`, `@molstar/plugin` (core, never its React UI), and of
  `@molstar/ui` only the headless models: `commands` (the manager, its types, `validate`), `history`, `log`, `status`,
  `forms`. No `.tsx`, no `@molstar/ui/dom`, `shell`, `stage`, `components`; rxjs only in `src/engine/bridge.ts` (lint).
  Why: the plugin's commands, undo and log are those models, so a custom UI binds the same objects the default one does.

## Ownership

Each model has one owner; the engine is the truth for the data tree only. The core owns `history` and `log`; each area's
section names its own models as they land.

## Composition

- **A spec is plain data** (`StructPluginSpec`): `features` (ordered, the core first), `extensions`, `config` (a patch
  over `DefaultStructPluginConfig()`), `overrides` by part id, `finalize` (the engine spec's last word). It holds the
  features themselves, never ids looked up in a registry; a default is a fresh value a host edits.
- **A feature** (`StructFeature`): `id`, `title`, `depends`, `engine` (its registry entries, behaviors, config, composed
  into the engine spec, plugin › Engine), `models(ctx)`, `commands(ctx)`, `groups`, `settings`, `init(ctx)` returning
  its disposal; each area adds the fields its feature declares (formats, session kinds, targets, …) with its section. An
  extension is a feature from another package (`version`); a lazy one is a stub with `load()` (plugin › Extensions ›
  Lazy).
- **Two contexts.** An extension's (`StructExtensionContext`): the models, `settings` (the composed features' settings
  params' values, by feature id), `report(issue)` (in the run in flight), and, amendments, `config`, the `storage` port
  and its `persistKey`, `runs.scope` (plugin › Commands › Runner), `commands` (the manager untyped by id: `run`,
  `group`, `registered`; slice 3, for a lane command that composes others, the command language's `script.run`). A
  built-in's (`StructFeatureContext`) adds the engine, `runs.guard`, `checkpoint.add` (plugin › History › Checkpoint),
  `engineData` (the bridge's write of each update: what a derived model follows, plugin › Scene) and `settle.add` (a
  source of its own pending work `settle` waits for). Why: the engine, the guards and the checkpoint are the plugin's
  insides; an extension reaches the engine through its `engineHook` only (plugin › Extensions).
- **`Feature.with(options)`** (`featureWithOptions`): a built-in narrowed by its own options, checked against its PD
  params (`checkArgs`, as a run's args): an unknown key or a value of another kind throws
  `struct.compose.invalid-options` with `field` and `allowed` in `data`. Why: a typo in a host's composition fails where
  it is written.

### Built-in features

`core` is always first and never removed (a spec without it, or `overrides.core: null`, fails
`struct.compose.core-missing`): the plugin makes the context, the commands, the history and the log, and its commands
are `history.undo`, `history.redo`, `history.go`. `DefaultStructPluginSpec()` and `MinimalStructPluginSpec()` list the
built-ins as they land (each area adds its feature at its merge); each its own module, `spec-default.ts` and
`spec-minimal.ts`, beside `spec.ts` (the types and helpers, no feature); the root exports the minimal one and its
features, `@molstar/struct-plugin/default` the default one and every feature (plugin › The plugin › Names). Why: a
bundle of the minimal spec never reaches the optional features and the code their lazy chunks share. `security` (the
read policy's seam over the assets port, the link guard, `models.hostsPrompt`) and `settings` (`models.settings`, the
stores, `settings.*` and `storage.*`) follow `core` in both specs: the read policy and the preferences are always there.
A built-in's `assets(ctx)` gives a read seam, made before the engine (`StructAssetsContext`: the config, and the log and
run scope bound once the runner exists); the seams compose in the spec's order over the host's `readSeam`. A built-in's
context lists the composed built-ins (`composed`): the settings areas are their `settings` params, and every composed
part's label lines (`labels`) and tools (`tools`), and the pointer input's one hover registration
(`input.registerHover`). `hover` (plugin › Interaction) is in the default spec only: the minimal one has no hover. The
settings area of a feature is its id, or its `settingsArea` (the canvas feature's are `device`); two features giving one
area fail creation, `struct.compose.duplicate-settings-area`. Both specs list `camera`, `canvas` and `export` (the
export's rendering and encoders load with the first image). `volume` and `particles` are the default spec's only (their
engine parts load from chunks of their own: plugin › Volumes, plugin › Particles). `audio` (plugin › Models › Audio) is
the default spec's only, its player a chunk of its own. `snapshots` (the story, its playback and links, plugin › Session
› Snapshots) is the default spec's only: a minimal host shows no story. `look-menu` (plugin › Presets › Menu: the Preset
and Styles groups, their rows, the preset preview, quick styles, wiggle) is the default spec's only. Why: the bundle
bound (12 kB gzipped).

### Parts

- **Ids once**: a feature or extension id twice fails `struct.compose.duplicate-id`; a command id two features register
  fails `struct.compose.duplicate-command` naming both owners; a model name two features give,
  `struct.compose.duplicate-model` (EC-12).
- **Dependencies by id**: one absent fails `struct.compose.missing-dependency` naming the feature and what it needs; a
  cycle fails `struct.compose.cycle` naming the ids around it; one later in the list is moved before its dependent, the
  list's order kept otherwise, with the warning `struct.compose.dependency-order` (an issue of the creation).
- **Overrides by part id**: a feature's id (`null` takes it out, an object patches its fields),
  `<feature>.command.<command id>` (`null` leaves the command out, an object patches its definition: a title, a key; a
  lazy part's command is checked against its stub) or a behavior's id (plugin › Behaviors › Composed). An id nothing
  registers fails `struct.compose.unknown-override` (EC-221); one command overridden under two parts fails
  `struct.compose.override-conflict`. Why: a host trims or renames the default composition without copying it.
- **Every feature left out once still creates** (with what depends on it): tested over the default spec.

## Behaviors

What the plugin does on its own (`src/behaviors/`): a behavior (`StructBehavior`) wires declared triggers (`event`,
`state`, `gesture`, `key`) to commands, with params (`PD`, each with its default); registered, updated, switched off,
replaced and unregistered by id at run time, listed in `plugin.models.behaviors` (`BehaviorInfo`: owner, triggers,
on/off, params, the composition's defaults, `on`/`off`/`failed`, its issue, its last run's outcome). Why: a host sees,
switches and replaces every reaction the same way; nothing the plugin does on its own is hardcoded.

- **Effects are commands**, run through the context (`ctx.run`, `ctx.group`): recorded, undone or not by their effect,
  refused as any run. A behavior never writes a model or the engine. A feature's `init` only wires; every reaction that
  runs a command a person could run is a behavior in its `behaviors`.
- **Declared triggers only**: a context call for a trigger it did not declare fails it with
  `struct.behavior.undeclared-trigger` (EC-389). The plugin owns each subscription: `unregister` (or off) ends them,
  aborts its runs in flight through its signal, and nothing it opened calls it after (EC-386).
- **A throw** in `register`, `update` or a handler unregisters it, listed `failed` with `struct.behavior.threw`; the
  occurrence's other behaviors and listeners still run; on again registers it (EC-382). A refused or failed effect is
  its `last` outcome, logged as any run's; no retry (EC-384).
- **Ids** are `<owner>.behavior.<name>`, one namespace with features and commands; their params are
  `StructBehaviorTable`'s, which each area extends where it defines a behavior (`declare module`), so `update` and
  `overrides` are typed by id.

### Events

The occurrences an `event` trigger hears (`StructEventTable`, extended by the areas that emit theirs): `command` (every
run the runner ran: id, args, origin, outcome, duration; a run refused before it starts is none) and `history`
(`committed` for a step a lane run or a group recorded, a gesture's coalesced runs once when the gesture ends; `undone`,
`redone`), `loaded` (a load that made something: its origin, whether the scene was empty, whether it set the camera
itself, what it made, skipped and its issues; plugin › Loading), and `snapshot` (`applied`, its key: a step shown, once
whichever path showed it: `snapshot.*`, playback, or the engine applying its list's current entry's own snapshot (its
keys, a loaded story's first: the bridge's `snapshotApplied`); an edit of the list (an add, a retake, a move) shows
nothing and is none; emitted before the step's on-load commands run; plugin › Session › Snapshots). An event object is
made only when something hears it.

- **A feature's occurrence** (`StructFeatureContext.events.emit`, after `wants`): one emitted in a group's run is held
  with the group's; one emitted in any other lane run goes out once that run's step is recorded, heard through its
  `command` occurrence, and never when it failed; outside a run at once. Why: a behavior never acts on a load that was
  rolled back, and its runs queue behind the load's step, not inside it.

- **Delivery** is synchronous, after the plugin's own reaction: the behaviors in registration order, then the host's
  listeners (`registry.listen`, what `plugin.events` builds on); a listener that throws is
  `struct.behavior.listener-threw` and the others still hear (EC-383).
- **Held inside a group only**: the occurrences of the group's own runs and the state changes they make reach the
  behaviors when it commits, in order, a state once with its value then and the narrowest scope it changed in; on a
  rollback none (EC-391). A beside run's (one that does not carry the group's scope) go out at once, and stay on a
  rollback. Host listeners hear the group's as they come. A commit run holds nothing: what its behaviors run queues
  behind it as its own step. Why: a behavior never acts on a group's change undone before it was seen; a group's runs
  are told apart by the scope they carry (every group has one: `@molstar/ui`'s group `scope`, a `{ origin }` by
  default).
- **A state trigger** runs once at register with its value (EC-385), then on each change; `event`, `gesture` and `key`
  wait for the next occurrence.
- **Gestures and keys** (`registry.gesture`, `registry.key`: the viewer forwards them): every gesture behavior whose
  pattern matches runs, two taking one gesture said once (`struct.behavior.conflict`); a key goes to the nearest scope
  (its own, `global`, `*`), the first taker wins, a shadowed one said once (`struct.behavior.shadowed`).

### Origin

A behavior's run carries its trigger's origin and the chain's depth in its scope (`scope.depth`): an event of a run,
that run's scope; a state's, the narrowest of the lane run's scope (narrowed: an open's `file`) and every run in flight,
a tie the deepest, else `host` (a change outside any run: the UI theme, a port); a gesture's and a key's, `person`
(another tab's write of the person's layer too). A run its handler starts at once takes the trigger being delivered; a
later one (after an await, a debounce) the narrowest trigger the behavior was given, never the last. Never wider than
what triggered it: a `link` run that changes a state makes a behavior run as `link`. A run is one deeper than its
trigger, a group's runs through the group's scope (`ctx.group`); past `config.behaviors.maxDepth` (8) the chain stops
with one `struct.behavior.depth` naming the behaviors (EC-387).

### Layers

On/off and params in three layers, last wins: the composition's (its defaults patched by `overrides[id]`), the host's (a
`behavior.*` run of any origin but `person`: held for the run, never kept; `plugin.behaviors` runs as `host`), the
person's (a run of origin `person`: kept in the `settings` store under `behaviors.<id>`, the Settings area `behaviors`,
read before the first register and again when another tab writes it; never in a session). A kept layer its params refuse
is dropped with `struct.settings.dropped` (EC-388). Off is not gone: listed with its params, an update while off only
stores them; `unregister` removes it (its kept layer stays for the next start); `reset` forgets the person's.

### Params

An update merges into the layer below key by key; an object param (a table: bindings, keys) merges by entry, an entry's
`null` kept as its value (the gesture runs nothing, the command has no key) and an entry's `undefined` removing it from
that layer, so the layer below shows again (a host's or a test's way back to what was there). Checked against the params
before anything changes (`invalid`, `struct.behavior.invalid`, naming `params.<name>`), then by the behavior's own
`check` (what a `Value` param holds: a table's entries), which a kept layer and an override pass too.

**Explained**: `plugin.behaviors.explain(id)` is a behavior's `explain(params)` now (`canvas.click@interact` →
`focus.set`, a replacement's own words), for Help; none without one, or when a host's throws. Why asked, not on the row:
only Help reads it, so the rows (published on every change) never compute it; Help asks again when `models.behaviors`
changes, so a replaced behavior or a changed table shows.

### Commands

`behavior.list` (read: each with its label, description, `category`, the behavior's or its owner's, so Settings groups
it, on/off and params), `behavior.params { id }` (read: the params' definitions, `PD`, what a Settings form draws;
`plugin.behaviors.params(id)`), `behavior.register` (`{ behavior, params? }`: a host's code, owner `host`, never `safe`;
a taken id `struct.behavior.duplicate-id`), `behavior.update`, `behavior.set-enabled`, `behavior.unregister`,
`behavior.reset` (`{ id? }`); an unknown id `struct.behavior.unknown` (`field: id`). Each a `view` run, never undone,
the core's; `plugin.behaviors` runs them as `host`. `models.settings.uiTheme` (`light` headless; the viewer's
`setUiTheme`, a change outside any run) is a state a behavior may follow.

### Composed

The composed list is each part's `behaviors` in the composed order (features, then extensions), then those a part's
`init` registers through its context (`ctx.behaviors.register`, owner the part), then a host's at run time; that order
is every trigger's. `overrides[id]`: `null` removes it (not listed), a behavior with the id replaces it in place (the
same id and params' names, else `struct.compose.invalid-options`: other params are another behavior),
`{ enabled?, params? }` patches its defaults (params its params refuse: `struct.compose.invalid-options`). An id twice
fails `struct.compose.duplicate-id`; an override of an id nobody registers, `struct.compose.unknown-override` (EC-221; a
lazy part's checked against its stub's `behaviors`). `StructOverrides` is a closed set: behavior ids, built-in feature
ids, `*.command.*`.

- **Params from the engine**: a built-in feature's behavior may give its `params` as a function of the engine
  (`StructBehaviorParamsContext`), read once at the first ask: `behavior.params`, an update, or its switch on (on by
  default: at once, never awaited by creation, counted by settle); until then it lists its patch's params. A failure
  lists it `failed` with `struct.behavior.params-failed` and leaves the plugin made; on again reads again. Static params
  are unchanged. Why: a behavior whose params are the engine's own representation params (the focus's surroundings, v5's
  groups) cannot list them before the engine is made, and a chunk that fails to load must not fail creation. Never a
  host's or an extension's (the engine is never public): `behavior.register` refuses one (`struct.behavior.invalid`); an
  override replacing one is compared by id only.

### What is not a behavior

A model keeping itself true (the scene following the engine, the selection following its structures, the engine's marks
of the selection, the current structures, the focus cleared when its structure goes or changes, the snapshots' list,
properties dropped with their structure) runs no command a person could run and has no off switch; nor does a rule of
the runner (`runs.finish`: the style layers' cells) or a command's own continuation (playback's and a transition's
frames, a step's on-load links run by `snapshot.apply`). Why: switching one off would leave the plugin inconsistent, not
behaving differently.

### Default behaviors

| Id                                          | Trigger                                                                                                                                               | Effect                                                                                                                                                                                     | Params (default)                                         | On  |
| ------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------- | --- |
| `core.behavior.keep-light`                  | event `history`; steps while a keep runs kept once after it, when it read an older history                                                            | `session.keep-light` (safe, view; it reads the tree once no lane run or group is open: `runs.idle`)                                                                                        | none                                                     | off |
| `scene.behavior.properties-on-load`         | event `loaded`: each structure the load made; an undo or a redo is no load, a replay (`history.restoring`) is skipped                                 | `structure.compute-properties` (a commit)                                                                                                                                                  | `properties`: none                                       | off |
| `camera.behavior.frame-on-load`             | event `loaded` that made something and did not set the camera itself (a session, a MolViewSpec file that keeps its own)                               | `camera.frame` (everything)                                                                                                                                                                | `when`: `first-load` (into an empty scene), `every-load` | on  |
| `core.behavior.pointer-bindings`            | gesture `*`: every surface, before its event                                                                                                          | the table's command for the gesture (plugin › Events › Bindings)                                                                                                                           | `table` (matrix)                                         | on  |
| `tools.behavior.canvas`                     | gesture `canvas.click`, key `canvas`, while a tool is on                                                                                              | `tool.pick` with the click's target; Escape: `tool.clear` (plugin › Tools › Tool mode)                                                                                                     | none                                                     | on  |
| `core.behavior.keys` (the `keys` feature's) | key `*`: every scope, after a nearer key behavior                                                                                                     | the keymap's command for the key in the nearest scope (plugin › Keys)                                                                                                                      | `table`: none (the commands' own keys)                   | on  |
| `sequence.behavior.follow`                  | event `loaded`: its first structure; state `focus`: the focused structure; skipped while a SeqViewSpec is shown and in a replay (`history.restoring`) | `sequence.show` (view)                                                                                                                                                                     | `focus`: on, `load`: on                                  | on  |
| `snapshots.behavior.click-links`            | gesture `canvas.click-link`: a plain click in the Interact mode                                                                                       | `snapshot.follow-link`: its `snapshotKey`'s step, else its link commands (each run as `link`)                                                                                              | none                                                     | on  |
| `focus.behavior.on-switch`                  | event `command` of a switch (assembly, model, symmetry); `history` undone, redone when the move cleared a focus                                       | `focus.set` of `focus.lost`                                                                                                                                                                | none                                                     | off |
| `focus.behavior.surroundings`               | none: the switch; the focus's drawing follows it (plugin › Focus › Surroundings)                                                                      | the focused part and its surroundings drawn (the engine's focus representation)                                                                                                            | v5's focus representation params (from the engine)       | on  |
| `particles.behavior.tiles-follow-camera`    | state `camera` (the default view's, mirrored at most once a frame), gated by state `particles` (a list read by tiles)                                 | `particles.stream-tiles` (transient, unrecorded; one in flight, a move meanwhile one more after it, dropped by `unregister`); with no tiled list a move runs nothing and allocates nothing | none                                                     | on  |
| `audio.behavior.stop-on-step`               | event `snapshot` (`applied`) while audio plays or loads                                                                                               | `audio.stop` (transient)                                                                                                                                                                   | none                                                     | off |
| `measurement.behavior.tool-keys`            | key `canvas`: Escape while the measure tool measures (else the key goes on)                                                                           | `measurement.cancel`                                                                                                                                                                       | none                                                     | on  |

The rest (the background following the UI, annotations) register with their features.

## Lifecycle

- **Creation** (`createStructPlugin(spec, options)`): the config patched over the defaults; the spec checked
  (Composition › Parts); the engine host made (plugin › Engine; `options.assets`, `clock`, `readSeam`); the runner, the
  history and the manager (its `groupHooks` the runner's); each feature's `models`, then every feature's `commands`
  (overridden, adapted, registered at once), its `groups`, then the lazy parts' stubs and the eager extensions' engine
  hooks (plugin › Extensions), then each feature's `init` (awaited: it may be async), all in the composed order; then
  the composed behaviors (plugin › Behaviors › Composed); then it resolves. No canvas until `attachCanvas`.
- **All or nothing** (EC-241): a throw in a feature's `models`, `commands` or `init` disposes what was made, in reverse,
  and rejects with `struct.compose.feature-failed` (`data.id` the feature, `detail` its message); a coded composition
  error passes as it is.
- **Disposal** (`dispose()`, a promise) first stops what is in flight: new runs are refused, an open group ends as
  failed (its checkpoint restored), running runs are aborted and awaited. Then it runs creation backwards, awaiting each
  step: the features' disposals (last first, each may be async), the manager retired, the runner, the engine bridge's
  error stream, the engine host (views, bridge, loop, engine), the log. Twice is once. The commands stay registered: a
  run or group (`commands.group`, its body never called) of a disposed plugin fails `struct.plugin.disposed`; `settle`
  resolves at once.

### Several plugins

Each plugin has its own engine, manager, history, log and keymap (EC-240), tested with two in one process. The engine's
process-wide parts are plugin › Lifetime's.

## Engine

- **The engine is private.** Made, owned and disposed by the plugin (`createEngineHost`, `src/engine/host.ts`); nothing
  public returns or accepts it, its cells, an rxjs observable or an immutable.js value. Why: a host that holds the
  engine pins its surface, and the engine can no longer be replaced.
- **A minimal engine spec** (`composeEngineSpec`): composed from the `engine` entries of the spec's parts (features,
  then extensions), in order, then `finalize`. Registry entries are concatenated, one entry object listed by several
  parts registered once; dynamic behaviors and config items are deduplicated, and two parts setting one differently fail
  `struct.compose.engine-conflict`. Each behavior is kept with the parts that list it. A provider conflict is the
  engine's to find at `init()`: `struct.engine.init-failed`, its message as detail. Why: ignored engine parts cost
  startup, and a behavior nobody listed is one nobody tests.
- **Refused behaviors**: a part listing the engine's highlight-loci or select-loci behavior fails
  `struct.compose.engine-refused`, naming the hover scheduler or the selection's reaction. Why: they act on every
  pointer move and click and draw the marks themselves, beside the plugin's one highlight (plugin › Interaction ›
  Channels) and its selection (plugin › Selection); the canvas is their mark provider through the bridge instead.
- **The static built-ins are always on**: the engine's `init()` makes the state, representation, camera and misc
  behaviors and the interactivity and label managers in every composition; a spec cannot remove them.
- **Lazy parts** (`lazyEnginePart`, `src/extensions/lazy-part.ts`, a module of its own: it goes with the chunk that uses
  it): a built-in's engine part only some runs need (the `engine` shape: registry entries, behaviors, config) loaded
  from its chunk and registered through a registrar at the first `ensure` (a failure undoes it, a later call retries),
  undone at the feature's disposal; an undo while it loads wins (what registers after it is undone at once). Why: the
  same route as an extension's (plugin › Extensions › Engine hook), so nothing a run registered outlives its feature.

### Transient cells

Cells of the data or the behavior tree that are a drawing, not the document: the focus's surroundings. The readers of
the document ask a state's hook (`transientCells(state)`, `src/engine/transient-cells.ts`: a `WeakMap`, all a
composition without a drawing carries); the chunk that draws installs a filter (`transient-filter.ts`) while it owns its
cells. Never a scene node or a State tree row; not in a checkpoint (a restore leaves them out and the drawer draws
again: `restored`), a session's data or behaviors level, or a step (its data and behaviors; a step applied keeps the
live drawing's behaviors and draws again); a `view` run that changed only them changed nothing (the effect check, the
conformance; children's order is the document's). Why: the focus is transient, and a drawing restored from an old
checkpoint or a step, or saved in a session, would outlive the focus it shows. Owned, not by tag: an engine behavior
someone else composed is theirs, and the drawer stands aside. The walk is one pass over the tree per checkpoint while a
filter is installed. Filters are kept by owner (the focus's, a played animation's): the readers see them as one.

## Engine bridge

- **One file, `src/engine/bridge.ts`, is the only rxjs** in the plugin (lint). It subscribes to the engine's streams and
  feeds the plugin's own states and streams (`@molstar/core/reactive`): the data tree's changes, the updating flag, the
  tasks, the log, coded errors, the canvas's events, a snapshot transition the engine starts on its own (`transitions`,
  once a start: the story takes it over), and its interaction (hover, click, drag, key: `followInput`, the engine's own
  event objects passed as they are). Why: the engine moves off rxjs later; then only this file changes.
- **One write per engine state update**: cell events during an update (the data tree's `isUpdating`) are collected and
  written as one `EngineDataChange` (`changed`, `removed`, `revision`) when it ends; a transaction is one update; a
  change outside an update (a cell's state set) is one write. Why: derived models recompute once per update, not once
  per cell. The one exception: a load derives what it built inside its transaction (`StructSceneModel.deriveNow`, plugin
  › Loading) for the preset it composes next; the end's write derives it again.
- **Zero subscriptions after dispose** (`liveSubscriptions`); its streams complete. The canvas's streams are followed
  while a view is attached (`followCanvas`, `unfollowCanvas`).
- **What it gives the engine**: on each attach, the canvas's click slop from `config.interaction.clickSlopPx` (the
  engine's input observer's `clickSlop`, plugin › Events › Pointer), and the canvas as the mark provider of the engine's
  highlight and select managers (removed on detach). It reads no selection and marks nothing itself: it says which
  representations the engine made, recreated or rebuilt in place (`representations`, a ref each: a new object has no
  marks, a rebuilt geometry may lose them; v5's select behavior marked them again) and the selection's reaction marks
  them. Why: the engine's canvas behaviors that do it (highlight and select loci) also act on the pointer, which is the
  plugin's (plugin › Events), so they are not composed; without a provider the hover and the selection mark nothing.
  Volume streaming's camera is given by its feature (plugin › Volumes › Streaming), not here: it reads a model, no
  stream.

## Lifetime

- **Views**: `attach(host, { id })` makes the host's canvas and gives it to the engine (`PluginContext.attachCanvas3d`),
  before or after a load: the engine adds the representations that exist. `detach` removes them from the canvas without
  destroying them (the scene stays) and disposes the canvas. The first view is `'main'` (`config.views.defaultId`).
- **One view** (`config.views.max`, 1): attaching while one is attached, or attaching, fails `struct.view.unsupported`;
  after a detach a new `'main'` can be attached. Why: the engine has one canvas, and it owns the representations' GPU
  objects.
- A host that cannot make its canvas fails `struct.view.create-failed`, the engine's message as detail; it does not
  count against the limit; nor does a canvas the engine refuses (`struct.view.attach-failed`: the engine rolls its side
  back, the canvas is disposed). An id is taken while its view attaches.
- **Re-attaching**: the engine follows each attached canvas (`behaviors.canvas3d.attached`, a stream of the canvas
  attached now, `undefined` after a detach); its own followers (the animation loop's wake, particle tiles' camera) move
  to the new canvas. `behaviors.canvas3d.initialized` tells only the first.

## Ports

The defaults are Node-safe: nothing of `src/engine/` imports the DOM.

| Port      | Default                                                                                                                                                                                                                  |
| --------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `assets`  | a new `DefaultAssetManager` per plugin, disposed with it; a host's manager passed through (`disposeWithPlugin: false` kept); wrapped by the read seams (`AssetReadSeam`: the security feature's policy-checking manager) |
| `storage` | `memoryStorage()`: in memory for the run (`keepsBetweenVisits: false`), values copied in and out as JSON                                                                                                                 |
| `clock`   | `manualClock()`: `now` is `performance.now()` (`{ now: 'frame' }`: the frame time); frame time starts at 0 and moves only by `step(ms)`, which runs the frames asked for before it, once each                            |
| `files`   | `bytesFileSink()`: `save` resolves with the file, nothing is written                                                                                                                                                     |
| `canvas`  | none; `headlessCanvasHost()` on request, importing `@molstar/plugin-headless` and the native `gl` only when a view attaches                                                                                              |
| `media`   | none: `audio.*` is blocked, `struct.audio.unsupported` (EC-366); the DOM host's plays through an `HTMLAudioElement` (plugin › Models › Audio)                                                                            |

- **The clock drives the engine's loop** (`EngineLoop`): a frame asked for runs the loop's `tick` at the clock's frame
  time, synchronously, and asks again while the canvas has work or a state animation runs. The engine's own loop (the
  global animation frames) is never started. Why: tests and exports step frames deterministically.
- **An idle canvas given work asks for a frame**: the attached canvas's `wake` (a state update's representations, a
  camera move, a resize) and a state animation's start (the bridge's `canvas` events) ask the clock for one. Why: no
  other frame comes; without it a snapshot step's scene waits for the next settle.
- **The held clock** (`engine/ports.ts`, `holdableClock`): the port is wrapped once (`StructFeatureContext.clock`, an
  extension's `StructExtensionContext.clock`); a run that renders frame by frame (a video) takes it, `clock.hold()` → a
  stepper, one holder at a time (a second hold throws; the export lane already serializes them). While held the port's
  own frames run nothing (those asked before are dropped and asked again at the release), `now` is the held time (the
  port's `now` at the hold, rounded up to a whole millisecond: a frame time `t0 + n` is exact, EC-309), and settle
  neither lists nor drives a frame. `step(ms, signal?, { timeoutMs }?)` moves the held time, runs the frames asked for
  before it once each (the loop's tick, a story's, a trajectory's, a transition's), then waits for the features' and the
  engine's pending work without frames and without the runner's and the pointer's sources (the holder's own run is in
  flight), bounded by the step's `timeoutMs` (else `config.settle.timeoutMs`). `release()` gives the frames back; the
  holder releases on every outcome. A manual port keeps its `step`, inert while held. Why: a story and a trajectory play
  on the clock port, and stepping it is the only way they render frame-exact, the same frames on every run (EC-309).

### Storage

- **The port**: `StructStorage` is `get`, `set`, `remove`, `keys(prefix)`, optional `estimate(prefix)`, `readSync` (a
  small value before the first paint: the theme) and `watch(prefix, onChange)` (another tab wrote a key). `set` rejects
  with a `StorageError`, `struct.storage.full` or `struct.storage.unavailable`. Why: the host owns storage; the plugin
  imports no DOM.
- **Default: memory for the run** (`memoryStorage()`): a library keeps nothing between visits unless the host passes a
  store (`options.storage`). The in-memory storage copies values in and out as JSON, and its `MemoryStorageArea` is
  shared by the storages of one browser's tabs in tests.
- **Keys**: `<persistKey>/<store>/v<version>[/<id>]`; no `persistKey`, no prefix. One plugin per `persistKey` on a page:
  a second one fails to create (`struct.storage.unavailable`) until the first is disposed. The key (and the watch of
  another tab) is taken when the settings load, in `init`: a creation that fails before holds nothing, one whose load or
  a later feature fails lets it go. Why: two writers of one key overwrite each other.
- **Two tabs**: last write wins per key; with `config.persist.crossTab: 'reread'` the stores watch their prefix and the
  settings re-read a store another tab wrote. `off`: each tab keeps its own until it reloads.

## Models

`plugin.models` is one object, read-only from outside: `history` (`@molstar/ui`'s `HistoryModel`, plugin › History),
`log` (`@molstar/ui`'s `LogModel`, plugin › Reporting › Log), `behaviors` (plugin › Behaviors), `tasks` (plugin ›
Reporting › Tasks), `keys` (plugin › Keys), `ext` (extensions' models by id), and each feature's models by name (an
extension's under `ext[id]`). Each area adds its names to `StructModels` where it defines them (`declare module` on
`commands/types.ts`).

### Overlay

- **Committed ⊕ pending**: a read model an edit changes is composed once, here, as its committed value with each open
  transaction's optimistic value laid over at its key (`overlay`, `models/overlay.ts`; ui commands §4.8): every reader
  (a view that never heard of transactions included) sees an edit in the flush it is made, its rollback in one flush,
  and a settle to the dragged value not at all. With no key open the committed value itself (no copy); with keys open,
  only the records on their paths copied. Why: a value shown in two places is one value (the source of truth is the
  optimistic part).
- **Keys from the model's identity**, one key function per area beside its model: `cell:<ref>/<form path>` (a
  `ParamsFormModel`'s path, `type:cartoon/alpha`: a form's key is the cell's) and `cell:<ref>/visible` (`cellKey`: the
  scene's nodes, `composeCell` for a node's params), `density:<structure>/<channel>/ <field>` (`densityKey`). A view
  begins an edit through the model (`models.density.edit`, `models.scene.edit`, `models.scene.editParam`), which makes
  the key, the send and whether it is live (from its command: one that re-makes is not).
- **Composed**: `models.scene` (a node's `visible`), `scene.read-node` (a node's params), `models.density` (Volumes ›
  Streaming), `models.canvas.look` (`look:<view>/<section>.<item>`, `edit`, `committedLook`: what the engine draws, the
  checkpoint, the export and the marks read), `models.looks.layers` (`layer:<ref>`, `editLayer`, `committedLayers`),
  `models.clipping.cuts` (`cut:<ref>/<field>`, `edit`, `committed`; `clipping.list` returns it; what a cut is on, a
  choice: `live: false`, an empty set refused at its end, EC-97; how it is drawn, `drawing`, sent as
  `clipping.show-cut`'s options) and `models.move.poses` (`pose:<ref>`, `edit`, `committed`; `move.list` returns it). A
  model read by its own command reads the engine again after each engine write and each run of that command
  (`EngineRead`): an equal read keeps the value. A model kept per structure (`models.density`, `models.looks.layers`)
  forgets a structure at its removal (the engine's write naming it removed). Why: no stale entry outlives it.
- **The committed value, by name**: `models.<area>.committed(…)`, `scene.read-node { committed: true }`. History and
  checkpoints read the engine's tree; so does what decides on the engine (a hide's layers, the clipping settings' ghost)
  (committed by construction); a save waits for the open edits first (Persistence).
- **The engine reads sends, not the overlay**: the canvas follows a live edit a send behind, a `live: false` one at its
  release.

### Audio

`models.audio` (`src`, `state`: `idle`, `loading`, `playing`, `paused`, `failed`; `time`, `duration` in seconds) and
`audio.play { src }`, `toggle { src? }`, `pause`, `stop`, `close`: the `audio` feature (default spec only), transient
and `safe` (the descriptions' audio links run them, plugin › Markdown). Never in a session or a checkpoint.

- **One player per plugin**: another `src` closes the one open first; a report from a closed player changes nothing.
  Why: a narration is one voice.
- **The media port plays bytes** (`options.media`: `open(source) → { play, pause, seek?, onState, dispose }`, source
  `{ name, bytes, type? }`). The plugin reads them: `src` resolved like an image (the engine's URI resolvers: an `.mvsx`
  entry as a data URI, held already), else read through the policy as origin `file` (the security part's manager,
  `forScope`), both within `config.markdown.maxAudioBytes` (32 MB, the core config's `markdown` area: the descriptions'
  items; `struct.security.bound-exceeded`). Why: the policy and its bounds judge audio as any file's read; the port
  imports the DOM, the plugin never does. The engine's audio element is not used.
- **A resolver's output is trusted**, not judged by the policy: resolvers are the composition's (the MolViewSpec
  archive's, an extension's), never a file's; a malformed data URI fails `struct.audio.failed`.
- **No port, no audio**: every `audio.*` is blocked, `struct.audio.unsupported` (headless, EC-366). A refused or failing
  read fails the run with its code (the policy's issue reported) and leaves `failed`; a player that will not play (a
  browser's autoplay rule) fails `struct.audio.failed`, and an error the player reports later sets `failed`.
- **The states**: `play` reads (`loading`), then starts the port's player (`loading` until its `play()` resolves), then
  plays; the same `src` resumes the same way, or is `Already playing`. What was asked while it starts wins: a pause
  leaves it `paused`, a stop `idle` at the start, a close or another source drops it. `pause` while loading opens it
  paused; `stop` pauses and seeks to the start (`idle`, `src` kept), while loading drops the read; the end reached is
  `idle` at the start; `close` disposes the player and clears `src`. `toggle` with another `src` plays it, else pauses
  what plays or loads and plays what is open; with nothing open it fails `struct.audio.no-source`.
- The player is a lazy chunk (`features/audio/player.ts`), loaded at the first run.

## Commands

- **One definition** (`StructCommand`): `@molstar/ui`'s `CommandDefinition` over the plugin's context, plus `effect`
  (required), `safe`, `cancellable`, `reshapesScene`, `view`, `dryRun`, `coalesce`, `needs`, `record`.
  `run(args, ctx, signal, options)` returns ui's `CommandResult` with typed `data` and fails by throwing a coded error.
  No views in a definition. `plugin.commands` is ui's `CommandManager` itself.
- **The adapter** (`toDefinition`) makes each one ui's definition: `needs` folded into `when` (a need not composed:
  `blocked`, `struct.command.needs-missing`, `data.needs`; `page` is never composed headless), `run` through the runner;
  `definitionOf` finds the Struct\* definition again.
- **A `target` param that is a free value** (a `TargetInput`) reads as the `target` format in the menu's sentence
  (`fields.target`, read when first wanted), unless the command declares its own `target` field. Why in the adapter:
  every area's target commands get the sentence at once, from the one convention they already follow.
- **A `structure` param that is text** (a structure's ref) reads as the `structure` format likewise: a loaded structure
  by its name as the scene's rows show it ("1CBS", "1CBS (2)") or its ref, its value the ref, its choices the loaded
  ones, its value read as the name in the sentence (ui's format `label`); empty is the command's own default; a name not
  loaded is `not-found`, naming the loaded ones (a ref removed since its choice: by the name it was shown by). The menu
  starts it at the one loaded structure when one is (the adapter's `defaults`); a host's or an agent's run gets the name
  resolved to its ref, before any menu exists too (`commands/structure-format.ts`, the formats port's base). Why: a ref
  is never what a person types.
- **A command that acts on a loaded structure says so**: `needs: ['loaded-structure']` (`LoadedStructure`), a need read
  at run time, never a composition one: while no structure is loaded it is `blocked`, "Nothing is loaded." (or "No
  structure is loaded." beside a volume; `struct.command.nothing-loaded`, EC-6), before its own `when`; the menu greys
  it, a key is refused, a host is told. Declared by the representation, component, contents, measurement, superposition,
  structure, trajectory and clipping commands that change a structure, `camera.frame`/`orient`, `selection.all`, `set`,
  `around`, `expand`, `invert`, the named selections, `focus.set`/`keep`, `preset.save-current`; not by reads, the
  view's own (`camera.reset`), hover or highlight. Why declared, not inferred from a param's name: a command's need is
  its definition's, and a reviewer reads it there.
- **Priority and aliases** (ui's `priority`, `alias`; commands §4.3): a command says what it is also called and how much
  it matters now. The loads are first while nothing is loaded (`whileNothingLoaded(n)`, `commands/adapter.ts`): Download
  structure, Open files, Download file, Download density, in that order; then 0. Their aliases: "fetch", "load", "open",
  "download" (Download structure; Export no longer takes "download"), "upload" (Open files), "url" (Download file),
  "map", "emdb" (Download density). An extension's stub declares them as its loaded commands do (the listing's fields).
  Why declared: what a person looks for first is the command's, not the menu's guess. The commands' context is set again
  as the scene's roots change, so what reads it (a priority, a `when`'s reason, the open menu's rows) follows a load.

### Icons

- **Struct\*'s glyphs are its own** (`commands/icons.ts`, `StructIcons`): the molecular concepts no generic set covers
  (the representation types, the scene's kinds, the measurements, the picking levels), drawn to ui's rule for an app's
  glyphs (styles §4.1) and registered for ui's `Icon` (`@molstar/ui/icons`' `registerIcons`, headless) by
  `registerStructIcons()`: `createStructPlugin` before its commands are made (a command's `icon` names them), the viewer
  at its start, the Struct* stories' preview (a mock draws without a plugin; a test's plugin registers them itself).
  Again is a no-op. Their names type-check by augmenting ui's `AppIconNames`. Why: `@molstar/ui` names no app's concept;
  commands, menus and toolbars carry icon names as data.

### Label words

- **Struct\*'s words in labels are its own** (`commands/label-words.ts`, `StructLabelWords`): the initialisms `pdb`,
  `cif`, `nmr`, `em`, `rmsd`, `sasa`, `dna`, `rna` and the spellings `PDBe`, `3-10` (`threeTenHelix` → "3-10 helix"),
  added to ui's label rule (`addLabelWords`, ui's styles §2) by `addStructLabelWords()` where the glyphs are registered
  (Icons). Again is a no-op; never removed: the plugin's registrations are global for the page, as the glyphs' are. Why:
  `nameToLabel` runs in the forms, the params rows, the command sentences and Struct\*'s own words; ui keeps the web's
  and drawing's words only.

### Effects

A `view` command that declares `replacesData` (showing a snapshot step) rebuilds the data level: it runs in one engine
transaction, is not checked against its effect, and drops the redo list (a redo would restore onto a scene it was not
taken against); it is no step. `commit` (the document; one step), `view`, `transient`, `read`, `output` (beside the lane
or in it, ui's §4.7), `history` (undo, redo: refused while the lane is busy, EC-130). A `view`, `transient`, `read` or
`output` run is checked against what it changed while no lane run started meanwhile (`config.commands.checkEffects`, on
unless a production build): a change of the engine's data tree or of a checkpoint level's revision is logged as
`struct.command.effect` (warning). Why: a misdeclared effect breaks undo and concurrency silently. An `output` that
declares `restores` (a video playing a story or a trajectory) is put back by the runner: History's checkpoint (the tree,
every level) taken before it and restored after it, on every outcome, outside History (no step; a restore that fails is
`struct.command.restore-failed`, a warning); it is not checked. The lane holds every commit asked for meanwhile, so the
restore never undoes another run's commit. Why: a story step sets more than the tree (the look, the behaviors, the
levels); one checkpoint puts all of it back, as an undo does.

### Ids

`<area>.<verb>` or `<area>.<verb>-<noun>`, kebab-case; an extension's areas are its id and those its stub declares
(`stub.areas`: `pae` for Model Archive's `pae.fetch`), never a built-in area; two extensions declaring one area fail
creation (`struct.compose.duplicate-area`), a duplicate command too (`struct.compose.duplicate-command`). A generated
command is `<base>.<kind>.<key>` (Generated, below). Ids are stable: keys, bindings, overrides and links name them.

### Runner

- **Every run** gets a run id (the log's context), its read scope (`options.scope`, else
  `{ origin: options.origin ?? 'person' }`: its own, never the lane's; `runOrigin(options)` is that origin, what every
  reader of who asked reads (a command, a step's origin, a group's scope, a behavior's layer), never the raw option, as
  a run with none is a person's and one given a scope only is its scope's), passes the guards (`runs.guard`: a refusal
  fails the run with its code before anything runs; the security part's link check), then its effect's path. A failure
  that is not an abort is logged at error with its code, command and run.
- **`narrow(scope, work)`** (`runs.narrow` for a feature): the lane run's reads judged in `scope` for `work`, then its
  own again; it narrows only (`file`, `link` < `url` < `person`, `host`, `script`), else `struct.command.scope-widened`.
  Why: an open reads as its file, whoever asked for it.
- **`scope()`** is the scope of the lane run in flight (its origin and what the read policy added), `undefined` between
  runs: the policy-checking asset manager judges every read by it. Why: one lane run at a time, so the lane's scope is
  the scope of every read it causes; a page has no async context.
- **`runs.finish(work)`**: work every lane run (a commit or a group) does after its own, inside its transaction and
  step, before the step is recorded: what a feature keeps derived in the document (style layers' compiled cells). Why: a
  derived write outside a run would have no checkpoint and could land inside the next run.
- **A step's label** is the command's title unless its run names it (`StructCommandReturn.label`: "Preset: <title>").
- **`StructFeatureContext.commands`** is the manager: a lane command composes others in a `group` joined by its run's
  own signal (the manager's `options.signal`).

### Typed

`StructCommandTable` maps every built-in id to its args and result; each area adds its ids where it defines them
(`declare module '…/commands/table.js'`). `run`'s args are required when a command has a required field, its result is
the table's, a dry run's value `StructDryRunTable`'s (else a `SceneDiff`); an extension's id runs untyped.
`plugin.api.<area>.<camelVerb>` is generated from the ids (`createApi`: a helper made once per name, `then` never one)
and runs the same command. **Probes**: `src/_test/api-types.ts`, in the package's `tsconfig` `files`, holds a
`@ts-expect-error` per typed path; `tsc -b` fails when a probe's line compiles. Every lane that adds typed commands adds
its probes.

### Lazy

`lazyCommands(stubs, load, make, alive?)` (`commands/lazy.ts`): `@molstar/ui`'s `lazyRuns` (commands §4.2.1) over
`StructCommand` with the plugin's codes. One definition, the stub, in the feature (id, title, effect, params, `when`,
`check`, `needs`); the chunk gives only the runs by id (`make`), made once at the first run (runs at once share one
load; a failed load is `struct.data.chunk-failed`, tried again next run). An id the chunk lacks is
`struct.data.chunk-failed`; a plugin disposed during the load makes nothing (`alive`: `struct.plugin.disposed`).
`representation.hide`/`show`, `scene.pick` and `camera.save-view` are lazy in their minimal features. Why: the minimal
bundle carries their definitions only, and a stub never disagrees with its code.

### Conformance

`checkConformance(plugin, { cases, skip, checks })` runs every registered command through `ConformanceChecks`: an
unknown key is `invalid` naming it (EC-246); `describe` and a run agree; a run returns an outcome and never throws; the
effect matches what changed (the document compared by value: the engine's tree as JSON and each level's checkpoint, so a
level's value is plain data); a `view` run may add a step only when its command declares `queues` (the measure tool's
`start` and `pick`): the document must be what its last queued step left and its undone steps must restore it (each undo
accepted); a `commit` that changed something is one step and its undo restores the document; `changed: false` adds no
step (EC-9); a failed commit leaves nothing. A lane's checks join `ConformanceChecks` at its merge; every lane's
commands enter the suite through the default composition.

### Results

A run returns ui's `RunOutcome` (`StructResult`), never thrown; a failure's specific code is `detail.code` (a thrown
coded error's `code`, with its `data`), cataloged in plugin › Codes. A need missing is `blocked`
(`struct.command.needs-missing`).

- **Classes for control flow, codes for programs**: `invalid` (the args, a field's format, `check`: with `field` and
  `allowed`), `blocked` (`when`, a need, the lane for a `history` run), `not-found`, `aborted` (the signal, never logged
  as an error), `failed` (a throw, its checkpoint restored). A refusal's `{ message, code, data? }` from `when` or
  `check` is the outcome's `detail`. Why: a host branches on the class and logs the code, never the words.
- **`changed: false`** is no step and says so (EC-9); a switch takes the wanted state, so the same call twice changes
  nothing the second time.
- **What a run reports beside its result** goes to the log with its run id (plugin › Reporting › Log); a long run is a
  task with its progress (plugin › Reporting › Tasks).

### Menu

The command menu's model, DOM-free; `@molstar/ui`'s `CommandMenu` draws it (`src/commands/menu*.ts`).

- **What the plugin keeps** (`MenuHost`, small): the parts the menu reads (the composed ones, then a lazy one as it
  loads), the formats port's slot, the groups. A format named twice fails creation, or the lazy part's load
  (`struct.compose.duplicate-format`). Before a menu model exists every group is registered as declared and the port is
  empty: a host's `run` relies on each command's `check` (target commands read their targets there).
- **`createStructMenu(plugin, { groupMin?, prefixes?, forms? })`** (`@molstar/struct-plugin/commands/menu`, apart from
  the main entry, so a host that draws no menu carries none of it). The first one installs the formats port
  (`menuFormats`: `target` built in, read by the target reader: live words (`selection` with what is selected now,
  EC-13), named selections, the composed keywords by fuzzy match, two addresses to fill on an empty field; a text the
  reader refuses, a broken query with its position, is `invalid` on its field for `run` and the sentence alike; a
  query's language is its second control, shown only while the text reads as a query (EC-5), its value the qualified
  text; a keyword, address or query that selects nothing is `notFound` (`not-found` for a host, a warning in the
  sentence) naming where it looked; a query's completion is explained (its language, what it selects, where); a target
  in two structures or more lists one row per structure, `@<ref>: <target>`, named as the scene's rows name them
  ("1CBS", "1CBS (2)"); then each part's `menu.formats`) and the shown groups (`MenuGroups`, a lazy contribution after
  every part's own: a group only while it holds `groupMin` listed commands at any depth, 3, the viewer's
  `menu.groupMin`, 0 all; made again on the next read after the commands change; a smaller group's commands browse as
  ungrouped ones; a group with a shared argument always stays). Each menu holds its `groupMin` until `dispose`, the
  latest still held applying. Its prefixes: the parts' `menu.prefixes(ctx)` then the host's, a char once (a later one
  `struct.menu.prefix-taken`, a throw `struct.menu.prefix-failed`, each left out), read again when a lazy part loads; a
  command's own form by id, opaque (the viewer's view), found only while its command is registered.

- **A browsed row's preview**: the manager's preview port takes a command's `preview` value `{ show(): () => void }`,
  shows it while the row rests (after ui's browse delay) and calls what `show` returned when the highlight moves, the
  menu closes or a run starts. Why: the overlay is the command's (a preset's, plugin › Presets › Menu); the plugin only
  times it.

### Generated

Commands made from what is loaded (F-CMD-11; `src/commands/menu-generated.ts`), through `@molstar/ui`'s lazy commands.

- **Prefixes are declared statically** (`StructFeature.generated`, a lazy stub's `generated`): `{ prefix, key? }`,
  `<base>.<kind>` and the shape of a key. An id under one with a key of that shape is accepted before anything is made,
  before `init`, before a lazy part loads (EC-10): a key or a binding naming it is not reported missing (`hasCommand`),
  an override `<owner>.command.<id>` passes creation when its owner declared the prefix, applied when the command is
  made (`null` leaves it out). A typo of the base, or a key of another shape, is reported (EC-390); a well-shaped key
  the data lacks (`selection.set.chain.Z`) cannot be known before `make` and is accepted.
- **Ownership**: an override of an id another part registers fails creation (`struct.compose.unknown-override`); a
  prefix over another part's registered command fails it too (`struct.compose.duplicate-command`, both owners); a
  source's id outside its owner's prefixes is left out.
- **Sources** (`ctx.generated.register({ make, groups? })`, `stale()` when what it reads changed; `dispose` takes its
  groups away): `make` runs on the next read that needs them (`query`, `children`, a `get` of an id they may hold, a
  run), never per change, and returns `undefined` when nothing it lists changed. Their groups join the parts'.
- **The selection's**: `selection.set.chain.<auth id>` and `selection.set.entity.<id>` for the current structures, in
  Select › By chain, By entity; each runs `selection.set` with an expression of its chain or entity (an id a text would
  misread, `AA` or `1`, selects what it names), `view` and `safe` as `selection.set`, its `count` on its highlighted row
  ("12 residues · 96 atoms", EC-13); made again when the ids or the entities' descriptions change. They enter the
  conformance suite as any command. The Select group carries the mode as its shared argument (`op`: Replace, Add,
  Subtract, Intersect; `@molstar/ui` commands §2.3): `selection.set` sits in it, and a generated command passes the mode
  it is given to `selection.set`.
- **The selection's queries** (`src/commands/menu-queries.ts`; v5's `StructureSelectionQueries`, its amino acids,
  nucleotides and elements): made with something loaded, in Select's groups, each `selection.set` with the shared mode.
  `selection.set.keyword.<key>`: the keyword registry's by kind: Type (polymer, protein, nucleic, ligand, ligand with
  connected, water, ion, lipid, branched, coarse, non-standard, hydrogens; a built-in keyword no group lists joins it,
  `all` is `selection.all`'s), Structure (helix, sheet, backbone, side chains, with the trace, trace), Rings and bridges
  (rings, aromatic rings, disulfide and NOS bridges), Manipulate (surroundings, surrounding ligands and atoms,
  complement, covalently bonded, covalently or metallic bonded, bonded component, whole residues: v5's that the registry
  has; they read the selection's atoms: greyed "Select something first: it reads the selection" with nothing selected,
  "Select atoms first (the selection is 4 volume cells)" with other kinds only), and a part's keywords under its title
  (`select.part.<id>`: a composed feature's `targets.keywords`, a lazy stub's `keywords`; any other, one registered
  later, under More). The key is the keyword's name, or one made from it (lower case, any other character `-`:
  `Proline_Only` → `proline-only`), never dropped; a keyword whose key another has is left out and said once
  (`struct.selection.query-key-taken`). The set is made again when the registry's keywords change (its key holds them),
  on the next read after a change of the scene. `selection.set.residue.<code>`: v5's amino acids and nucleotides (RNA's
  and DNA's together, "Select adenosine (A, DA)"), matching author component ids as v5's, each greyed "None in the
  loaded structures" where no current structure holds one by the same ids (each model's read once).
  `selection.set.element.<symbol>`: the elements the current structures hold (`uniqueElementSymbols`), by name ("Select
  sulfur (S)"). A title is "Select" and the keyword's description. What a query selects is said on its highlighted row
  (its count, as By chain's), never resolved to list it: listing costs nothing per structure size.
- **The look's groups** (the `look-menu` feature's, plugin › Presets › Menu): Preset (its rows
  `structure.apply-preset.<id>`, `structure.apply-preset`, `preset.save-current`, `preset.remove-saved`; the mode its
  shared argument) and Styles (`representation.color-by`, `.color`, `.set-palette`, `.add-layer`, `.wiggle`, the quick
  styles' rows `structure.apply-style.<id>`), the families Scene's toolbar opens the menu at.

### Links

- A link and a snapshot's on-load commands run as origin `link`; only commands flagged `safe` run, and
  `config.security.linkCommands` (default `'safe'`; a list of ids or `area.*`) only narrows them. A refused link is
  `struct.security.link-refused`, its reason naming the command ("runs `data.load-url`: not allowed from a
  description").
- The flag's rule, in the conformance suite (`checkSafeFlag`): a safe command's effect is `view`, `read` or `transient`;
  a `commit` one is safe only when it changes nothing but visibility; `settings.*` and `storage.*` never are, and a link
  refuses them even when flagged (they change what the person keeps). Why: the flag sits where the effect is known.

## History

- **A `commit` run is one step** (`@molstar/ui`'s `HistoryModel.run`, labelled by the command's title or the run's
  `label`, its `target` the run's or its text `target` argument: History's row says what it changed) taken in one engine
  transaction (`state.data.transaction`, its own revert on a throw) with a checkpoint; a run that throws or aborts
  restores it (F-HIST-1); `changed: false` is no step (EC-9). A run inside a lane run or a group is part of its step
  (`within`), never a step of its own.
- **Gestures coalesce** (EC-134): runs with the same `gesture` and the definition's `coalesce` key are one step, its
  checkpoint taken at the first (an open history group keyed by both); ui's `endGesture` closes it (the runner's
  `endGesture`, a transaction's commit), told `committed` once then; another run closes it too. A discarded gesture (a
  cancelled drag, its runs put back) is no step and tells nothing. A command a transaction sends coalesces.
- **Undo is a command**: `history.undo`, `history.redo`, `history.go { step }` (the position after `step`; `0`, before
  every step: History's Start), effect `history`. Refusals are `blocked` from `when` with their code:
  `struct.history.nothing-to-undo`, `…nothing-to-redo`, `…too-old` (past the kept checkpoints, EC-131), `…unsafe` (a
  change outside commands, `history.invalidate`, EC-133); a move to the latest step `struct.history.latest`, to an
  unknown one `struct.history.not-in-history` (`history.go`'s `check`: `invalid`); `history.go`'s `when` refuses while a
  change runs (`…unsafe`) or with nothing to move (`blocked`), never a failure.
- **Bounds**: `config.history.limit` steps keep their checkpoint (the history's `checkpoints`); past
  `config.history.maxCheckpointBytes` over every kept checkpoint (each estimated as the latest's size), the window
  shrinks, the oldest "Too old to undo", said once (`struct.history.checkpoints-dropped`, EC-132), and grows back when
  it fits; no per-step budget turns undo off. An undo slower than `config.history.applyBudgetMs` is said
  (`struct.history.slow-step`).

### Step labels

A step says what was done to what: a command naming a target and a theme or a style returns its run's `label` from the
one words module (`commands/step-words.ts`: `StepWords`, `targetWords`, `nodeWords`, `colorWords`, `inSentence`; loaded
with the first step that needs it, off the app's start), and `target: ''` (the target is in the label, not repeated
beside it): `representation.color-by` "Color all by secondary structure", `representation.set` "Show polymer as ball &
stick", `representation.color` "Color ligand red", `representation.add-layer` "Add transparency layer to water" (no
article before a kind: it reads for every kind), a cleared value (`'clear'`) "Clear transparency on water", "Clear color
on ligand", a targeted `structure.apply-preset` "Apply polymer cartoon to 1CBS" (untargeted or over `all`: "Preset:
<title>"). A target reads by its `label` when it has one (what the person called it: a script's selection as written,
"resn REA"), else as typed; a node it names (`@ref`, `@ref: chain A`, `{ node }`) by its label, else its kind ("a
component"), never its ref ("chain A of 1CBS"); a compiled query "the query", a combination "the combined selection",
exact atoms "the picked atoms". A color by its name when it has one ("red", from `#ff0000` too), else as hex. A title
inside a sentence takes the forms' casing (ui's `nameToLabel`: "chain ID"), lower case but for initialisms and words
written their own way (`pLDDT`). Why: "Color by" with "all" beside it read as "Color by all", and a ref is no word
(reporting › Language: one module per area).

### Groups

The manager's `groupHooks` are the runner's: `begin` takes one checkpoint and one engine transaction (a history group),
`commit` makes it one step labelled by the group, `rollback` restores it; a group with no inner change is no step.
Joined groups (a lane command composing others) are part of their run's step.

### Checkpoint

The engine's data tree, held as its immutable value (persistent: it shares structure with the later trees, so holding it
costs only what changed since; restoring it is one engine update that rebuilds only the cells that differ, as the
engine's transaction does), and each checkpoint level's saved state (`CheckpointLevel`: `id`, `revision`, `checkpoint`,
`restore`; a feature adds one through `ctx.checkpoint.add`). Its size estimate is the tree's cells × 90 bytes (the
engine's snapshot of 10,000 cells retained 0.86 MB). Why not the engine's JSON snapshot: it costs time and heap per step
for what the persistent tree already holds.

## Keys

The `keys` feature (`src/features/keys/`, in the default spec) brings `core.behavior.keys`, which runs what a key gives,
and `plugin.models.keys`, which lists it. Keys are the plugin's and DOM-free: the viewer forwards a focused viewer's
keydowns (`input.keyInput(chord, modifiers, scope)`, the canvas's through the bridge as `canvas`); only the focused
viewer reacts (EC-240).

- **One keymap, the plugin's**: `@molstar/ui`'s keymap gets it as its app layer (a default's or the table's keys, every
  one: several keys per command; `null` where the table took them away), so `manager.shortcut(id)`, Help and the menu's
  caps show it; the manager's `handleKey(event)` reads a keydown as the plugin's key input (ui's rules: repeats, IME and
  handled events ignored, a text field keeps all but ⌘/Ctrl chords, an arrow-stepping control its plain keys, a control
  a press activates (a button, a link, a check) its Space and Enter, the scope the nearest `data-msui-scope`), so a
  viewer calling it runs a key once, through the behavior. Why the plugin's: keys are a behavior with layers, kept
  preferences and EC-390, the same headless.
- **Without the feature** (the minimal spec: no canvas, no Help) the commands' own keys, undo's mod+Z and redo's
  shift+mod+Z, run through ui's `handleKey` as they are; `input.keyInput` takes none.
- **Three layers, last wins**: the defaults (a command's own `shortcut`, else `DefaultKeys` for a command that carries
  none: `?`, mod+S, mod+O, Escape (`focus.escape`) global; B and alt+←, mod+A, F, R on the canvas; the story's ← →,
  Space, `,` `.` are the snapshots commands' own), then the behavior's `table` (command id → a key, a list, or `null`
  for none), itself layered as every behavior's params (plugin › Behaviors › Layers): the composition's
  (`overrides['core.behavior.keys']`), a host's `update` (held for the run), a person's remap (origin `person`, kept in
  `settings` under `behaviors.core.behavior.keys`), merged by entry. Why one table: a host changes one key without
  restating the rest, and Help's "Change keys" is one `update` (`remapUpdate({ command: keys | null | undefined })` in
  `features/keys/remap.ts`, a module of its own for a view's chunk: `undefined` is Reset). `personKeys(models.settings)`
  (the same module) is the person's entries as kept, what Help resets.
- **A table entry** is a key, a list of keys or `null` (none); another shape is refused in every layer (an override
  fails creation, an update is `invalid`, a kept layer is dropped with `struct.settings.dropped`) through the behavior's
  `check`, and never breaks the keymap.
- **Chords** are written once with `mod` (⌘ on macOS, Ctrl elsewhere) and compared by `@molstar/ui`'s chord id (`keyId`:
  `shift+mod+P` is `mod+shift+p`, `alt+←` is `alt+arrowleft`, a symbol's Shift its own); one that reads as no key is
  skipped, said once a set (`struct.keys.invalid`).
- **Scopes**: a command's `scope` (else its default's, else `global`); a key in a scope goes to that scope's commands,
  then the global ones; the first that can run (`describe`) takes it, so a scoped one that cannot run never swallows the
  global one (EC-20). None can: a key that never types (⌘/Ctrl without Alt) runs the nearest, refused with its reason
  (the behavior's `last`); a plain key goes on as a `key` event.
- **Shadows** (`keymap.shadows`): a key a scoped command has and a global one too; inside the scope the scoped one runs
  first, the global one elsewhere: not a conflict, but Help says it.
- **Conflicts** (`keymap.conflicts`): commands on one key in one scope; the one that runs is the table's over a
  command's own over a default, then the registration order. Between behaviors, a nearer scope's key behavior takes a
  key first and the shadowed one is said (`struct.behavior.shadowed`, B-5).
- **EC-390**: a default key to a command the composition lacks is skipped silently (the minimal spec has no selection);
  a host's or a person's is said once a set (`struct.keys.missing-command`). A generated id is a command before it is
  made (EC-10): its key binds and runs it once made.
- **The engine's canvas bindings** (rotate, zoom, clip, picking) are the engine's, never a key's (F-CANVAS-8).

## Targets

`Target` (`src/selection/types.ts`): plain JSON, what a command takes, a component holds, a session stores; an optional
`label`, what the person called it (a script's selection as written), is the words a step says and never resolves
anything (plugin › History › Step labels). Its `select` is an address form: `all`, `selection` (the live selection, read
at run time), `keyword`, `address`, `query` (with its `language`), `expression` (compiled MolScript), `bundle` (exact
atoms, with a `structureHash`), `node`, `combine` (union, intersect, subtract), `around` (a radius, whole residues by
default), `live` (`selection`, `focus`).

- **The target reader** (`plugin.targets`, `src/selection/reader.ts`) is the core's: every composition has it. Text is
  read in order: `selection`, `focus`, `all`; `@<node>`; a keyword (any case and number, `Ligands`) or an address; a
  named selection's name; `(`… MolScript; else a query in the default language. Two qualified forms come first:
  `<language>: <query>` (a composed language, `vmd: resname REA`) and `@<structure>: <target>` (the target in that
  structure only, `structures: [ref]`); `print` writes both, so what it prints reads back (the menu's language control,
  a completion row per structure). Why that order: words people type first, a query last, so a keyword never needs
  quoting. A name that also reads as a keyword or an address is `struct.target.ambiguous` with both readings
  (`data.readings`), never silently shadowed.
- **An address is never a query's word**: a chain before a space or an atom is capitals and digits (`B 50`, `A.CA`), a
  chain alone one capital (`A`); the query languages' words (`resi`, `resid`, `id`, `index`, `b`, `q`, `name`, …) and
  names like `HOH`, `REA`, `CA`, `1CBS` read as queries.
- **Parse once**: a query is compiled when read, never run; a broken one is `struct.target.invalid-query` with its
  offset (EC-5). A command's `check` reads and resolves its target (`targetRefusal`), so a broken query or an ambiguous
  target is `invalid` on its field before the run. Compiled queries are kept by (language, text), but for text naming a
  named selection.
- **The normal form** (`normalize`): keywords, addresses and queries compiled to an expression; unions and intersections
  flattened and sorted; live forms, nodes and bundles kept. `key` is its JSON: equal targets resolve once. `print` gives
  the text back where one exists (a query only in the default language).
- **Live parts are read when stored** (`snapshot`, EC-279): a component, a named selection, a focus hold what the
  selection or focus selects then, never a live reference; an empty selection read so is `struct.selection.empty`. A
  node, anywhere in the target (inside a `combine` too), is its own target in its structure: unless the target names its
  structures, the stored one keeps those its live parts were read in (a node's, the selection's or focus's own). Why: a
  component's selection read alone would reach every current structure.
- Components compile what the engine reads itself (static keywords, MolScript) to its own types and the rest through the
  reader (`compile`): addresses, other languages, extensions' keywords, `around`.
- `Loci` never appears on the main entry's types; the plugin's features use the engine's atoms internally.

### Resolution

- **Per structure**: in the structures a target names, a node's own, else the current ones (plugin › Scene › Current
  structures). Each compiled form's atoms are cached by (key, structure version), least recently used past
  `config.targets.cache.size` (256): a repeated target (a layer, a hover label) costs a lookup. Live forms, nodes,
  bundles and combinations holding them resolve each time.
- **Numbering**: addresses read author numbering (`config.targets.numbering`: chain, number and insertion code as papers
  print them); `label:` or `numbering: 'label'` reads label numbering. A number two residues share selects both unless
  the code is given (EC-270). Forms: `A`, `A:12-40`, `A:12-40.CA`, `A:12A`, `2` (an entity), a list, read permissively
  (`A/120`, `A 120-130`, a trailing comma); a chain alone reads as an address only in capitals, so a lowercase word
  stays a query.
- **Keywords** are a registry: the built-in set (`all`, `polymer`, `protein`, `nucleic`, `ligand`, `water`, `ion`,
  `lipid`, `branched`, `coarse`, `non-standard`, `backbone`, `sidechain`, `hydrogens`, and the rest of v5's
  `StructureSelectionQueries`: `trace`, `sidechain-with-trace`, `helix`, `sheet`, `ring`, `aromatic-ring`,
  `disulfide-bridge`, `nos-bridge`, `ligand-with-connected`, `surroundings`, `surrounding-ligands`, `surrounding-atoms`,
  `complement`, `covalently-bonded`, `covalently-or-metallic-bonded`, `bonded-component`, `whole-residues`; each v5's
  own query, so its atoms are v5's: `selection/_test/keywords-v5.test.ts`; v5's `current` is the `selection` form, its
  hidden internal queries no keyword) and `StructFeature.targets.keywords`. Words apart read as one (`aromatic rings`).
  One no composed feature has is `struct.target.unknown-keyword`.
- **A keyword of the selection** (`TargetKeyword.ofSelection`: v5's `referencesCurrent`, its expression reading
  `current`) is a live form: resolved, each structure's selection is its current, as v5's `getSelection` gives the
  selection manager's (none: empty); stored (`snapshot`), for one structure (the target's, else the selection's only
  one): its expression with that structure's selection read then in place of `current` (an empty selection
  `struct.selection.empty`; a selection in several structures and none named `struct.target.ambiguous`). Several
  structures are stored one target each (`snapshotPer`): a component each (`component.add`), a layer's query each
  (`asQuery`'s `per`). Never compiled alone, never cached. Why: a component of the surroundings keeps what they were
  when made, as a selection stored does (EC-279), and a structure's query never holds another's atoms.
- **What a keyword reads is attached first on a command's path** (`TargetKeyword.ensure`, v5's `ensureCustomProperties`:
  `helix` and `sheet` the engine's computed secondary structure): `targets.prepare(target)`, awaited by `selection.set`
  (and `add`, `remove`, `intersect`), `focus.set`, and every component made (`ensureComponents`: `component.add`,
  `representation.set`, the focus's component), for the structures in scope. Resolution stays synchronous and reads what
  is attached: a command's `check` (`targetRefusal`), hover, the look's layers and themes, the measurements, `resolve` /
  `resolveLoci` from code and the API's reads see nothing for `helix` or `sheet` on a structure nothing attached it to
  (no cartoon, no sequence band, no command above run on it). A resolution of such a keyword is never cached (attaching
  does not move the structure's version). Why: a command's `check` resolves synchronously; attaching is an async
  computation (DSSP).
- **Languages** are composed (`StructFeature.targets.languages`): MolScript is built in; `QueryLanguages` brings PyMOL,
  VMD and Jmol from `@molstar/query-language`'s transpilers, a chunk of their own its `init` loads (at creation, not at
  the first query: reading a target is synchronous, a command's `check` reads it), so a minimal plugin carries none and
  MolScript (`src/selection/molscript.ts`) imports no transpiler. The default language
  (`config.targets.defaultLanguage`, `pymol`) falls back to MolScript where it is not composed. PyMOL text may name a
  named selection.
- **Ambiguity**: a target meant for one structure (a focus, a measurement's point) that selects atoms in several is
  `struct.target.ambiguous` on its field, `data.structures` and `data.allowed` naming them (`config.targets.ambiguous`:
  `ask`; `all` takes the first). A target that names its structures is never ambiguous.
- Nothing selected is `struct.target.not-found` where a command needs atoms (a selection operation, a focus, a camera
  move), with what was searched.

## Reporting

### Tasks

`plugin.models.tasks` (`StructTasksModel`, `src/models/tasks.ts`) is a read-only facade: `byId` (a keyed state's
readers), `list` in start order, `busy`, `children(id)`, `cancel(id)`; the writer (`begin`, `progress`, `end`, the
engine's, `dispose`) is the runner's and the bridge's, never reachable from it. Never a history step.

- **A command run is a task** (`run:<n>`, `run` the id `plugin.events.command` carries), labelled by its title, from the
  runner's start to its end; a group is one (its label). Its `progress` is what the command reports through its options'
  `onProgress` (the runner passes one that updates the task, then the manager's and the caller's: one closure and one
  options object a run).
- **Progress allocates nothing per update**: written in place on the task, published once a microtask (a new task object
  for the keyed state, the list's version raised; the list is made when read). Why: an export's tiles or a fetch's bytes
  report hundreds of times a second.
- **An engine task says its line** (`StructTask.message`, written in place like the progress): a read whose length is
  unknown (a compressed body) reports its bytes only as "Downloading... 1.20 MB" with an indeterminate progress, so the
  message is what a view shows of it.
- **Parent and children come from the runner**, not `@molstar/ui`'s `runs` (which has no parent link): a run given
  another run's signal is that run's child, a run carrying the open group's scope the group's; the engine's tasks (the
  bridge's `tasks`) during a lane run are its children (`engine:<n>`), cancellable as it is; outside any run, roots that
  cannot stop.
- **Cancel is the signal only** (F-LOG-3): `cancel(id)` walks to the root and aborts it, a run through the manager's
  `cancel` (its outcome `aborted`), a host task through its own controller, every descendant with its own; a run whose
  definition says `cancellable: false` is listed without Cancel (`cancel` false). A run's `@molstar/ui` run is the one
  of its command that is `running` and not yet a task's when the runner starts it: exact, since the manager calls a
  command right after its run turns `running` and one lane run at a time does (a queued one never is).
- **`plugin.runTask`**: listed when asked for, its work in a chunk of its own: a core `Task` (an observed context whose
  abort the signal requests at once, its progress tree's root the task's progress) or a label and an async function
  given `{ id, progress, signal }` (`id` its task's: the `parent` of parts it starts as tasks of their own); `options`:
  `signal` (the caller's, aborting it too), `cancellable` (true), `parent` (default the lane run it is called in),
  `holds` (false: below). An abort rejects with `struct.task.aborted`, never logged; a failure is logged
  (`struct.task.failed`, at error) and rejects with its error.
- **A task that holds the app** (`StructTask.holds`; v5's `useOverlay`): the task's choice, not the viewer's. A command
  declares it (`StructCommand.holds`: `export.image`, a person waiting on a download, a copy or a tiled image;
  `superposition.by-tm-align` and `superposition.by-ligands`, v5's TM-align and MCCS), a run's `holds` overrides it
  either way (beside `quiet`), a host task takes it as `runTask`'s option; default none. A viewer shows a holding root
  over everything past its wait, any other task as its pill. A load never holds (the author, 2026-11-27: a load's
  progress is the pill). Why the task's: whether a person must wait is known where the work is asked for.
- **A quiet run is no task** (`StructRunOptions.quiet`): not listed, and its `command` occurrence carries `quiet` (a run
  in a gesture carries its `gesture`, so a drag's sends read as one) (`export.image` neither sets nor ends the queue's
  `running` for it: no busy overlay, a person's export beside it keeps its own; under `config.export.queue: 'refuse'` it
  never makes a person's export busy, which waits its turn). Why: a view's own work after an option changes (the Export
  view's preview) is nobody's task, so a status line says nothing of it; marked at the source, not filtered by its
  message. Its failure is still logged.
- **Shown after a delay**: a view draws a task once it has run `config.reporting.tasks.showAfterMs` (500) by its
  `started` (the plugin's clock); the status column shows a root with its children as its parts (`@molstar/ui`'s status
  tasks with `parent`).

### Codes

Two code systems: a run's class (`RunErrorCode`: `invalid`, `blocked`, `not-found`, `aborted`, `failed`) for control
flow, and a specific code `struct.<area>.<what>` for what exactly happened, cataloged (plugin › Codes). Cancellation is
`aborted`, never a failure and never logged.

### Log

- **One log**: `plugin.models.log` is `@molstar/ui`'s `LogModel` (bounded, `config.reporting.log.max`); an entry carries
  `code`, `context` `{ command, run, open }`, `action` and `count` (ui's `LogEntry`; `StructLog.entries` is the model's,
  typed). Debug entries only with `config.reporting.log.debug`.
- **A repeated entry is one entry** (`config.reporting.log.mergeRepeats`, `per-run`): the same code, source, kind, text
  and run or open raises the first one's `count` (EC-332, the model's `repeat`); a run that ended starts anew.
- **An issue is an entry of an open** (`report`): creation is open 0, `beginOpen` starts the next; `plugin.issues` lists
  the current open's issues, cleared by the next open (EC-333: the first open's stay in the Log, "Show issues" lists the
  current open's only). A feature's `report` inside a run carries the run.
- A failed run logs its message at error with its code, command and run, and Retry as its `action` (its command and
  arguments: the Log's button, as the status line's); engine errors arrive from the bridge as `struct.engine.*` issues.

## Codes (the catalog)

Every specific code the plugin raises (`StructCodeCatalog`, its rows in `src/reporting/catalog/`, loaded lazily by
`loadCodeCatalog`: a code is a string where it is raised, only a message needs its row, and the rows are about 10 kB of
the minimal bundle). `createStructPlugin` awaits `loadCodeCatalog` first, so every message a plugin makes (a thrown
error, a run's outcome, a refusal, a log entry, an issue) has its text. Code that runs with no plugin (a bare
`StructLog`, a helper in a test) and asks before the rows are loaded gets the code with its values
(`struct.x.y {"id":"a"}`) and starts the load; a test that asserts a text and makes no plugin awaits `loadCodeCatalog`.
The load is one attempt: a failure sticks, and creation rejects with an error naming the catalog chunk. A test checks
that the sources raise only these, that a test raises each, and that this table lists each. Class `issue` is a log
entry, `error` what creation, `attachCanvas` or `settle` reject with.

| Code                                     | Class     | Message                                                                                  | When                                                                                                                                                            |
| ---------------------------------------- | --------- | ---------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `struct.compose.core-missing`            | error     | A spec needs the core feature first                                                      | creation: `core` is not the first feature                                                                                                                       |
| `struct.compose.duplicate-id`            | error     | Two parts have the id "{id}"                                                             | creation: a feature or extension id twice (EC-12)                                                                                                               |
| `struct.compose.missing-dependency`      | error     | "{id}" needs "{dependency}", which is not composed                                       | creation: a dependency absent (EC-12)                                                                                                                           |
| `struct.compose.cycle`                   | error     | Features depend on each other in a cycle: {ids}                                          | creation: a dependency cycle (EC-12)                                                                                                                            |
| `struct.compose.dependency-order`        | issue     | "{dependency}" was moved before "{id}", which needs it                                   | creation: a dependency later in the list (a warning)                                                                                                            |
| `struct.compose.unknown-override`        | error     | No part "{id}" to override                                                               | creation: an override of an id nothing registers (EC-221)                                                                                                       |
| `struct.compose.override-conflict`       | error     | The command "{id}" is overridden through "{a}" and "{b}"                                 | creation: two overrides name one command under two parts                                                                                                        |
| `struct.compose.invalid-options`         | error     | "{id}" options: {problem}                                                                | `Feature.with(options)`: options its params refuse; a behavior's override with params its params refuse                                                         |
| `struct.compose.duplicate-settings-area` | error     | Two features give the settings area "{area}"                                             | creation: two features with one `settingsArea` (or id)                                                                                                          |
| `struct.compose.duplicate-model`         | error     | Two features give the model "{name}"                                                     | creation: a model name twice                                                                                                                                    |
| `struct.compose.duplicate-area`          | error     | The command area "{area}" is declared by "{a}" and "{b}"                                 | creation: two extensions' command areas (an id, a stub's `areas`) are one                                                                                       |
| `struct.compose.duplicate-command`       | error     | The command "{id}" is registered by "{a}" and "{b}"                                      | creation: a command id twice, naming both owners (EC-12)                                                                                                        |
| `struct.compose.feature-failed`          | error     | "{id}" could not be created: {message}                                                   | creation: a feature’s models, commands or init threw; what was made is disposed (EC-241)                                                                        |
| `struct.compose.engine-conflict`         | error     | Parts '{a}' and '{b}' set the engine's {what} differently                                | creation: two parts list one behavior or config item with other values                                                                                          |
| `struct.compose.engine-refused`          | error     | Part '{part}' lists the engine's {what}: {why}                                           | creation: a part lists an engine behavior the plugin does itself (the canvas highlight and select)                                                              |
| `struct.engine.init-failed`              | error     | The engine could not be created                                                          | creation: the engine’s `init()` threw (its message as detail)                                                                                                   |
| `struct.engine.error`                    | issue     | The engine reported an error                                                             | an engine error log line (its message as detail)                                                                                                                |
| `struct.engine.cell-failed`              | issue     | A step of the data failed                                                                | an engine cell that failed (its error as detail)                                                                                                                |
| `struct.view.unsupported`                | error     | At most {max} views can be attached                                                      | `attachCanvas` past `config.views.max`, or an id attached already                                                                                               |
| `struct.view.create-failed`              | error     | The canvas could not be made                                                             | `attachCanvas`: the host’s canvas threw                                                                                                                         |
| `struct.view.attach-failed`              | error     | The canvas could not be attached                                                         | `attachCanvas`: the engine refused the canvas                                                                                                                   |
| `struct.plugin.disposed`                 | failed    | The plugin is disposed                                                                   | a run after `dispose`                                                                                                                                           |
| `struct.plugin.settle-timeout`           | error     | Not settled after {ms} ms: {pending}                                                     | `settle` past its timeout, naming what is pending                                                                                                               |
| `struct.plugin.clock-paused`             | issue     | The clock draws no frames: settle does not wait for one                                  | `settle` with a frame asked for on a paused clock: told once per pause                                                                                          |
| `struct.command.effect`                  | issue     | "{id}" is a {effect} command but changed the document                                    | development builds: a `view`, `transient`, `read` or `output` run changed what a commit changes                                                                 |
| `struct.command.restore-failed`          | issue     | "{id}" could not put the document back: {reason}                                         | a `restores` run whose checkpoint failed to restore                                                                                                             |
| `struct.command.needs-missing`           | blocked   | "{id}" needs {needs}                                                                     | a need of the command is not composed (`data`: the needs)                                                                                                       |
| `struct.command.nothing-loaded`          | blocked   | Nothing is loaded.                                                                       | a command needing a loaded structure (`needs: ['loaded-structure']`) while none is (EC-6)                                                                       |
| `struct.history.nothing-to-undo`         | blocked   | Nothing to undo                                                                          | `history.undo` with no step                                                                                                                                     |
| `struct.history.nothing-to-redo`         | blocked   | Nothing to redo                                                                          | `history.redo` with nothing undone                                                                                                                              |
| `struct.history.not-in-history`          | not-found | That step is not in the history                                                          | `history.go` to an unknown step                                                                                                                                 |
| `struct.history.latest`                  | blocked   | That is the latest step                                                                  | `history.go` to the step already latest                                                                                                                         |
| `struct.history.too-old`                 | blocked   | Too old to undo                                                                          | a step past the kept checkpoints (`config.history.limit`, EC-131)                                                                                               |
| `struct.history.unsafe`                  | blocked   | Changed outside the history: cannot undo                                                 | a step before a change outside commands (EC-133)                                                                                                                |
| `struct.history.checkpoints-dropped`     | issue     | Undo keeps the last {kept} steps: the scene is large                                     | the checkpoints past `config.history.maxCheckpointBytes`, said once (EC-132)                                                                                    |
| `struct.history.slow-step`               | issue     | Undoing "{label}" took {ms} ms                                                           | a restore past `config.history.applyBudgetMs`                                                                                                                   |
| `struct.scene.not-found`                 | not-found | No {what} "{ref}"                                                                        | a scene command names a node that is not there, or not of its kind                                                                                              |
| `struct.target.unreadable`               | invalid   | "{text}" is not a keyword, a node or a MolScript query                                   | a component reads text it cannot read without the target reader                                                                                                 |
| `struct.target.unknown-keyword`          | invalid   | No keyword "{keyword}"                                                                   | a target names a keyword no component type has                                                                                                                  |
| `struct.target.cannot-combine`           | invalid   | "{keyword}" cannot be combined                                                           | a combination of a keyword with no query                                                                                                                        |
| `struct.target.no-structure`             | failed    | No structure to apply it to                                                              | a target with no current structure (F-STRUCT-8)                                                                                                                 |
| `struct.target.not-found`                | not-found | The target selects nothing                                                               | a target that selects nothing where atoms are needed: a selection, a focus, a camera move (F-SEL-4)                                                             |
| `struct.component.no-target`             | invalid   | Nothing to modify by                                                                     | `component.modify` without a target                                                                                                                             |
| `struct.target.invalid-query`            | invalid   | {language} query at {offset}: {error}                                                    | query text that does not compile, explained with its position and never run (EC-5)                                                                              |
| `struct.target.unknown-language`         | invalid   | No query language "{language}" is composed                                               | a query in a language no composed feature brings                                                                                                                |
| `struct.target.ambiguous`                | invalid   | It selects atoms in {count} structures: name one                                         | a target meant for one structure resolving in several, on its field                                                                                             |
| `struct.selection.empty`                 | invalid   | Select something first                                                                   | the live selection read where it is empty: named, made a component, measured (EC-70)                                                                            |
| `struct.selection.no-addition`           | invalid   | No picked part {n}                                                                       | `selection.move-addition` or `.remove-addition` past the additions                                                                                              |
| `struct.selection.bad-part`              | invalid   | A part past its data                                                                     | a `NodePart` naming cells, segments, groups, particles or instances past what its node has                                                                      |
| `struct.selection.bad-level`             | invalid   | A level of another kind                                                                  | `selection.set-granularity` or a part picked at a level its kind has not (a volume: cell, segment, whole volume)                                                |
| `struct.selection.no-history`            | invalid   | No earlier selection                                                                     | `selection.previous` or `.restore` past the history                                                                                                             |
| `struct.selection.no-named`              | not-found | No named selection "{name}"                                                              | `selection.apply-named` or `.remove-named` of a name not saved                                                                                                  |
| `struct.selection.query-key-taken`       | issue     | The keyword "{name}" makes the query key "{key}" another has: it is left out of the menu | two keywords whose names make one generated query key (`selection.set.keyword.<key>`), said once each                                                           |
| `struct.focus.surroundings-failed`       | issue     | The focus surroundings could not be drawn: {message}                                     | a focus surroundings draw failed                                                                                                                                |
| `struct.focus.none`                      | invalid   | Nothing is focused                                                                       | `focus.keep`, a `focus` target or `focus.again` with nothing to focus                                                                                           |
| `struct.measurement.needs-atoms`         | invalid   | A {kind} needs {n} atoms                                                                 | too few points, or too few added to the selection (F-MEAS-1)                                                                                                    |
| `struct.measurement.bad-value`           | invalid   | "{field}" takes {allowed}                                                                | `measurement.set-options` with a value its definition refuses (a number out of range, not a color)                                                              |
| `struct.measurement.no-option`           | invalid   | {what} has no option {options}                                                           | `measurement.set-options` with an option the measurement's kind has not (`MeasureStyleKeys`)                                                                    |
| `struct.measurement.failed`              | failed    | The {kind} could not be made: {reason}                                                   | the engine's measurement update failed (a label with no font in Node)                                                                                           |
| `struct.tool.unknown`                    | invalid   | No tool "{tool}"                                                                         | `tool.set` of a tool no part declares                                                                                                                           |
| `struct.tool.failed`                     | failed    | {message}                                                                                | a tool's command failed with no code                                                                                                                            |
| `struct.move.not-movable`                | invalid   | "{label}" cannot be moved: {reason}                                                      | a node whose transform command is not composed, a streamed volume, a shape without a provider, tiled particles, a shape not drawn                               |
| `struct.move.bad-pose`                   | invalid   | "{field}" takes {what}                                                                   | `move.set` or `.nudge` with a position, axis, angle or matrix that is not numbers                                                                               |
| `struct.shape.not-movable`               | invalid   | "{label}" cannot be moved: it has no provider of its own                                 | `shape.transform` or `shape.reset-transform` of a shape with no provider (a unit cell)                                                                          |
| `struct.shape.no-param`                  | invalid   | "{label}" has no param "{param}"                                                         | `shape.update` of a param the representation does not have                                                                                                      |
| `struct.clipping.not-found`              | invalid   | No cut "{ref}"                                                                           | a `clipping.*` command of a cut that is not there (the cuts listed in the data)                                                                                 |
| `struct.clipping.no-representation`      | invalid   | "{ref}" is not a representation that can be cut                                          | `clipping.add` with nothing to cut, or a representation that has no clip                                                                                        |
| `struct.clipping.no-shape`               | invalid   | No cut shape "{shape}"                                                                   | `clipping.add` or `.update` of a shape that is not plane, sphere, cube, cylinder or infiniteCone                                                                |
| `struct.clipping.bad-params`             | invalid   | {message}                                                                                | a cut's vector not three finite numbers (a size not positive, a direction of length 0), an angle out of range                                                   |
| `struct.clipping.full`                   | blocked   | "{ref}" has 16 cuts already: remove one first                                            | `clipping.add` or `.apply` on a representation at the engine's 16 clip objects                                                                                  |
| `struct.clipping.last-representation`    | blocked   | That is all the cut is on: remove the cut instead                                        | `clipping.apply { on: false }` of every representation the cut is on                                                                                            |
| `struct.clipping.cannot-keep`            | failed    | Only a cut among the first six keeps atoms whole                                         | `clipping.keep-whole` of a cut past the engine's six clipping groups                                                                                            |
| `struct.superposition.too-few`           | invalid   | Superposing needs two or more structures                                                 | a `superposition.*` command with fewer than two structures (or structures with atoms to pair)                                                                   |
| `struct.superposition.unusable`          | invalid   | "{label}" cannot be superposed {how}: {why}                                              | a structure that cannot contribute to the method (no polymer, not one chain, too few atoms, no mapping, unequal counts)                                         |
| `struct.superposition.failed`            | failed    | The superposition onto "{label}" failed                                                  | the engine's algorithm found nothing to pair (no convergence, nothing in common, no shared UniProt entry)                                                       |
| `struct.state.bad-selector`              | invalid   | Selector "{selector}": {why} at {at}                                                     | a node selector that does not parse (the position and what is expected)                                                                                         |
| `struct.state.not-found`                 | invalid   | No node "{ref}"                                                                          | a `state.*` command of a ref or selector that names no node                                                                                                     |
| `struct.state.ambiguous`                 | invalid   | "{selector}" matches {n} nodes: {list}                                                   | a one-node `state.*` command whose selector matches several (the data lists them)                                                                               |
| `struct.state.failed-cell`               | failed    | "{label}" failed ({reason}): retry it with force, or remove it                           | `state.update` of a failed cell, or an update whose values make the cell fail (it keeps its values)                                                             |
| `struct.state.no-path`                   | invalid   | "{label}" has no param "{path}"                                                          | `state.update` with a `path` that leads to no param                                                                                                             |
| `struct.state.no-transformer`            | invalid   | No transformer "{id}" for this node                                                      | `state.apply` of a transformer that is not registered or does not apply to the node (the data lists them)                                                       |
| `struct.state.bad-params`                | invalid   | "{field}" is not what it takes                                                           | `state.apply` or `state.run-action` with params its definition refuses (an unknown key, a wrong type)                                                           |
| `struct.state.no-action`                 | invalid   | "{action}" does not apply to "{label}"                                                   | `state.run-action` of an action the node does not offer (the data lists those it does)                                                                          |
| `struct.structure.no-assembly`           | invalid   | "{label}" has no assembly "{id}"                                                         | `structure.set-assembly` of an id the model lacks (`data.assemblies`)                                                                                           |
| `struct.structure.no-hierarchy`          | invalid   | No hierarchy preset "{id}"                                                               | `structure.apply-hierarchy` with a preset the engine lacks, or a structure without a trajectory                                                                 |
| `struct.structure.no-model`              | invalid   | "{label}" has no model {index}                                                           | `structure.set-model` past the trajectory                                                                                                                       |
| `struct.structure.no-models`             | failed    | "{label}" has one model                                                                  | `structure.set-model` of a structure with no trajectory of models                                                                                               |
| `struct.structure.no-symmetry`           | invalid   | "{label}" has no "{symmetry}"                                                            | `structure.set-symmetry` of a kind its model does not offer                                                                                                     |
| `struct.structure.no-bonds`              | invalid   | No bonds "{provider}" for "{label}"                                                      | `structure.set-bonds` of a provider not composed or not applicable (`data.providers`)                                                                           |
| `struct.structure.no-unit-cell`          | failed    | "{label}" has no unit cell                                                               | `structure.show-unit-cell` of a model without a cell; `structure.update-unit-cell` of a node that is no unit cell                                               |
| `struct.representation.unknown-type`     | invalid   | No representation type "{type}"                                                          | `representation.set` of a type not composed                                                                                                                     |
| `struct.representation.no-path`          | invalid   | No param "{path}"                                                                        | `representation.update` (and `structure.update-unit-cell`) of a path its params lack                                                                            |
| `struct.representation.bad-value`        | invalid   | "{path}" cannot be that value                                                            | `representation.update` (and the volume, particle and unit cell updates) of a value its param refuses: a choice it has not, a number out of range, a wrong type |
| `struct.view.none`                       | blocked   | No view is attached                                                                      | a camera command headless                                                                                                                                       |
| `struct.view.not-found`                  | not-found | No view "{view}"                                                                         | a camera command naming a view other than the one there is                                                                                                      |
| `struct.properties.failed`               | issue     | "{label}" failed: {message}                                                              | a custom property that failed to compute or fetch (EC-262), a cell that failed in a command's commit                                                            |
| `struct.properties.unknown`              | issue     | No property "{id}"                                                                       | a property no provider registers                                                                                                                                |
| `struct.properties.not-applicable`       | issue     | "{label}" does not apply to "{structure}"                                                | a property its provider refuses for that structure                                                                                                              |
| `struct.properties.no-structure`         | issue     | No structure "{ref}"                                                                     | a property asked of a structure that is not there                                                                                                               |
| `struct.compose.assets-outside-policy`   | error     | "{id}" gives a read seam after the read policy: it would read around it                  | creation: a built-in's `assets` listed after the security feature's                                                                                             |
| `struct.compose.policy-not-built-in`     | error     | The read policy "{id}" must be a built-in feature                                        | creation: the security feature as an extension or a lazy part (it would read unjudged)                                                                          |
| `struct.security.location-refused`       | issue     | {location}: {reason}                                                                     | a read the policy refuses (scheme, host, private network, a body from a file)                                                                                   |
| `struct.security.host-unconfirmed`       | issue     | The host {host} is not confirmed                                                         | a file's host outside the list before Allow once, or after Cancel (EC-282)                                                                                      |
| `struct.security.bound-exceeded`         | issue     | {what}: {size}, more than {bound}                                                        | a size a file sets past its bound; a read past its time or size (EC-280, EC-287)                                                                                |
| `struct.security.link-refused`           | failed    | runs `{id}`: not allowed from a description                                              | a `link` run of a command not flagged safe, or past `linkCommands` (EC-284)                                                                                     |
| `struct.security.redirect-refused`       | issue     | A redirect to a refused location: {reason}                                               | a redirect hop judged as a new read and refused (EC-283)                                                                                                        |
| `struct.security.credentials-refused`    | issue     | A location with credentials in it is not read                                            | a location with a user or a password (EC-288)                                                                                                                   |
| `struct.storage.unavailable`             | failed    | This browser does not keep data now                                                      | a save when nothing can be kept; a storage that throws (said once, EC-243)                                                                                      |
| `struct.storage.full`                    | failed    | Not kept: {store} holds {taken}                                                          | a save past its store budget or a full storage (EC-291); a preference past its budget                                                                           |
| `struct.storage.dropped`                 | issue     | The kept {store} are not read; the defaults are used                                     | a kept value of a newer or unknown version, or a migration that threw (EC-290)                                                                                  |
| `struct.storage.confirm-required`        | invalid   | Forget everything asks first: run it with confirm                                        | `storage.clear` run without `confirm` (its check refuses, `field: confirm`)                                                                                     |
| `struct.storage.no-items`                | invalid   | {store} keeps no items to forget by id                                                   | `storage.forget` of a preference store with an `id` (its check refuses, `field: id`)                                                                            |
| `struct.settings.invalid`                | invalid   | Unknown settings area or value: {problem}                                                | `settings.set` with an unknown area, name or a value out of range (EC-246)                                                                                      |
| `struct.settings.dropped`                | issue     | The kept {area} settings no longer fit; the defaults are used                            | a kept area its params refuse, at load                                                                                                                          |
| ---------------------------------------  | --------- | -----------------------------------------------------------------------                  | -------------------------------------------------------------------------------------------------------------------                                             |
| `struct.session.source`                  | invalid   | One source, not {sources}                                                                | `session.open` with no source or two (EC-246 style: the field names one)                                                                                        |
| `struct.session.unsupported`             | invalid   | {what} is not here yet                                                                   | `session.save` to storage, `session.open` from storage or a server (slice-2)                                                                                    |
| `struct.session.bad-thumbnail`           | invalid   | A thumbnail is a PNG data URL of at most {maxBytes} bytes                                | `session.save` with a thumbnail that is not one                                                                                                                 |
| `struct.session.unknown-level`           | invalid   | No level "{level}"                                                                       | a save or a step naming a level the session has not                                                                                                             |
| `struct.session.not-a-session`           | failed    | Not a session: {why}                                                                     | open: the bytes are no session, v5 session or archive of one; nothing changes                                                                                   |
| `struct.session.newer`                   | failed    | A session of version {version}: this viewer reads {ours}                                 | open: a newer major version; nothing changes                                                                                                                    |
| `struct.session.invalid`                 | failed    | The session is not valid: {first}                                                        | open: an error other than an unknown kind (a duplicate id across the data level, a bad cell value); nothing changes                                             |
| `struct.session.nothing-made`            | failed    | Nothing in the session could be made                                                     | open: every cell a placeholder (held files live only in the archive form)                                                                                       |
| `struct.session.too-large`               | failed    | The held files are {bytes} bytes, more than {max}                                        | save: an archive past `config.session.maxHeldBytes`, naming the largest files                                                                                   |
| `struct.session.confirm-required`        | invalid   | Clearing removes everything loaded: run it with confirm                                  | `session.clear` without `confirm` while something is loaded                                                                                                     |
| `struct.session.unknown-kind`            | issue     | "{kind}" is not in this composition: kept as a placeholder                               | open: a kind the composition lacks (its subtree kept, saved back unchanged); save: a transformer id that is no kind                                             |
| `struct.session.missing-asset`           | issue     | A file this session reads is not in it                                                   | open: a held file missing (a tree form, an input not saved): the cell a placeholder                                                                             |
| `struct.session.cell-failed`             | issue     | '{label}' could not be made                                                              | open: a cell failed to build; the open goes on                                                                                                                  |
| `struct.session.unknown-behavior`        | issue     | A behavior this session sets is not in this composition                                  | open: a behavior setting for a behavior not composed                                                                                                            |
| `struct.session.stale-step`              | issue     | The step "{key}" no longer applies to its base: retake it                                | open: a step whose patch does not apply to its base                                                                                                             |
| `struct.session.not-held`                | issue     | Held files are not in a tree                                                             | save: the tree form with held files (they reopen only from an archive)                                                                                          |
| `struct.session.unsaved-input`           | issue     | {n} inputs not saved: re-supplied on open                                                | save: inputs saved "not saved" (`config.session.unsavedInputs`)                                                                                                 |
| `struct.session.param-dropped`           | issue     | A param of "{kind}" is not a value                                                       | save: a param that is a function (an engine bug where it is a default)                                                                                          |
| `struct.session.v5.unknown-transformer`  | issue     | Cells of transformers this composition lacks were dropped: {list}                        | v5: transformer ids no translator claims, with counts                                                                                                           |
| `struct.session.v5.missing-asset`        | issue     | The file "{name}" is not in this session                                                 | v5: a file asset of a `.molj`, or one an archive lacks                                                                                                          |
| `struct.session.v5.partial-camera`       | issue     | The camera lacks {fields}: the defaults used                                             | v5: a camera with missing fields                                                                                                                                |
| `struct.session.v5.dropped`              | issue     | {what} is not kept                                                                       | v5: focus, selection bundles, host state no translator reads                                                                                                    |
| `struct.snapshot.not-found`              | failed    | No step "{key}"                                                                          | a snapshot command naming a key not in the story                                                                                                                |
| `struct.snapshot.no-transition`          | failed    | "{key}" has no transition                                                                | `snapshot.edit-transition` of a step without a transition (`snapshot.add-frame` makes one)                                                                      |
| `struct.snapshot.bad-frames`             | invalid   | {message}                                                                                | `snapshot.edit-transition` with a list of lengths that is not one per frame, or a frame that is not there                                                       |
| `struct.snapshot.none`                   | blocked   | No steps in the story                                                                    | a snapshot command that needs a step, with none                                                                                                                 |
| `struct.snapshot.nothing-removed`        | blocked   | Nothing to restore                                                                       | `snapshot.restore-removed` with no removal                                                                                                                      |
| `struct.snapshot.invalid-key`            | failed    | "{key}" is not a key                                                                     | `snapshot.set-key` to a word that is no id                                                                                                                      |
| `struct.snapshot.key-taken`              | failed    | A step "{key}" is there already                                                          | `snapshot.set-key` to a key another step has                                                                                                                    |
| `struct.snapshot.invalid-duration`       | invalid   | A duration is a number of milliseconds, or null                                          | `snapshot.set-duration` with a negative or non-number `ms`                                                                                                      |
| `struct.snapshot.confirm-required`       | invalid   | Clearing the story removes every step: run it with confirm                               | `snapshot.clear` without `confirm` while steps exist                                                                                                            |
| `struct.session.request-dropped`         | issue     | A URL's request headers or body are not saved                                            | save: a URL asset with headers or a body, `config.session.keepRequestHeaders` off                                                                               |
| `struct.session.v5.unknown-behavior`     | issue     | Settings of behaviors this viewer lacks were dropped: {ids}                              | v5: behavior cells of transformers this process does not know                                                                                                   |
| `struct.session.v5.unknown-link`         | issue     | Links and on-load commands this viewer cannot run stay text: {ids}                       | v5: a description link or on-load command whose command is not registered                                                                                       |
| `struct.snapshot.on-load-failed`         | issue     | The step "{key}" runs `{id}` on load: {message}                                          | a step shown whose on-load command (run as `link`) failed or was refused                                                                                        |
| `struct.snapshot.link-failed`            | issue     | A link to "{key}" runs `{id}`: {message}                                                 | a visual's link command (run as `link`) failed or was refused                                                                                                   |
| `struct.snapshot.apply-failed`           | issue     | The step "{key}" could not be shown: {message}                                           | playback: a step failed to show; playback stops                                                                                                                 |
| `struct.audio.unsupported`               | blocked   | No media player: audio plays where the host gives one                                    | `audio.*` with no media port (`options.media`; headless, EC-366)                                                                                                |
| `struct.audio.no-source`                 | failed    | No audio to play                                                                         | `audio.toggle` without `src` while no audio is open                                                                                                             |
| `struct.audio.failed`                    | failed    | The audio could not be played: {message}                                                 | `audio.play`, `audio.toggle`: the media port's player refused to play (the host's autoplay rule, an unplayable source)                                          |
| `struct.command.scope-widened`           | failed    | A run reading as "{from}" cannot read as "{to}"                                          | `runs.narrow` to a scope that reads more than the lane run's, or outside a lane run                                                                             |
| `struct.preset.unknown`                  | invalid   | No preset "{id}"                                                                         | `structure.apply-preset` of an id the registry lacks                                                                                                            |
| `struct.preset.not-applicable`           | invalid   | {reason}                                                                                 | a preset whose `applies` refuses a structure (its reason), a hierarchy preset on a loaded structure                                                             |
| `struct.preset.wrapped`                  | failed    | "{id}" is an engine preset: it applies for real, with no preview                         | a build or a dry run of a wrapped preset                                                                                                                        |
| `struct.preset.failed`                   | failed    | The preset failed: {message}                                                             | a preset whose build or apply threw (nothing is left changed)                                                                                                   |
| `struct.preset.missing-type`             | issue     | No representation type "{type}": skipped                                                 | a preset naming a representation type not composed (a warning)                                                                                                  |
| `struct.preset.missing-theme`            | issue     | No color theme "{name}": the representation's default is used                            | a preset naming a color theme not composed (auto's quality theme without its extension; a warning)                                                              |
| `struct.preset.no-title`                 | invalid   | A saved preset needs a title                                                             | `preset.save-current` with an empty title                                                                                                                       |
| `struct.preset.not-kept`                 | issue     | Not kept (no query to write them as): {labels}                                           | `preset.save-current` of components whose targets do not generalize (info)                                                                                      |
| `struct.preset.not-saved`                | not-found | No saved preset "{id}" of yours                                                          | `preset.remove-saved` of an app preset or an unknown one                                                                                                        |
| `struct.theme.unknown`                   | invalid   | No color theme "{name}"                                                                  | `color-by` or a preview of a theme not composed                                                                                                                 |
| `struct.theme.not-applicable`            | invalid   | "{label}" does not apply here                                                            | `color-by` of a theme that applies to none of the target structures (`data.field`), an annotation the structure lacks (EC-310)                                  |
| `struct.effects.no-representation`       | failed    | Nothing shown there to apply it to                                                       | `structure.explode`, `unwind` or `theme-strength` on structures with no representation                                                                          |
| `struct.effects.bad-color`               | invalid   | "{color}" is no color                                                                    | `structure.bounding-box` with a color that reads as none                                                                                                        |
| `struct.animation.effect-set`            | failed    | {message}                                                                                | `animation.play` of unwind or explode while the same effect is set (`structure.unwind`, `structure.explode`)                                                    |
| `struct.animation.cannot`                | failed    | {reason}                                                                                 | `animation.play` of an animation the engine says cannot play now (the interpolation with fewer than two snapshots)                                              |
| `struct.theme.no-representation`         | failed    | Nothing shown there to color                                                             | `color-by` of a target with no representation                                                                                                                   |
| `struct.theme.bad-palette`               | invalid   | No palette "{palette}"                                                                   | `set-palette` of an unknown name or a list with a non-color                                                                                                     |
| `struct.layer.bad-value`                 | invalid   | A {kind} layer value is {what}                                                           | a layer value of the wrong kind (a color, 0 to 1, a material, clipping groups, `clear`)                                                                         |
| `struct.layer.not-found`                 | not-found | No style layer "{ref}"                                                                   | a layer command naming a layer that is not there                                                                                                                |
| `struct.layer.many`                      | issue     | {count} style layers on "{label}": many layers slow updates                              | past `config.themes.layers.maxPerStructure` (a warning, never a refusal)                                                                                        |
| `struct.look.bad-value`                  | invalid   | {problem}                                                                                | `look.set` with an unknown key or a value its param refuses (`data.field`)                                                                                      |
| `struct.behavior.params-failed`          | issue     | "{id}" is off: its params could not be read ({message})                                  | a behavior’s params from the engine failed                                                                                                                      |
| `struct.behavior.threw`                  | issue     | "{id}" stopped: {message}                                                                | a behavior threw in `register`, `update` or a handler: unregistered, listed `failed` (EC-382)                                                                   |
| `struct.behavior.undeclared-trigger`     | issue     | "{id}" opened {trigger}, which it does not declare                                       | a behavior opened a trigger it did not declare: listed `failed` (EC-389)                                                                                        |
| `struct.behavior.duplicate-id`           | invalid   | A behavior "{id}" is registered already (by {owner})                                     | `behavior.register` of an id registered (EC-388)                                                                                                                |
| `struct.behavior.unknown`                | invalid   | No behavior "{id}"                                                                       | `behavior.update`, `.set-enabled`, `.unregister` or `.reset` of an id not registered (`field: id`)                                                              |
| `struct.behavior.invalid`                | invalid   | The params of "{id}": {problem}                                                          | `behavior.update` or `.register` with params its params refuse, naming the field (EC-388)                                                                       |
| `struct.behavior.depth`                  | issue     | Behaviors stopped {depth} runs deep from one occurrence: {ids}                           | a chain of behaviors past `config.behaviors.maxDepth` (EC-387)                                                                                                  |
| `struct.behavior.conflict`               | issue     | Behaviors {ids} all took {what}                                                          | two gesture behaviors took one gesture: both ran, said once (EC-383)                                                                                            |
| `struct.behavior.shadowed`               | issue     | "{id}" does not get {key}: "{by}" takes it first                                         | a key behavior shadowed by one in a nearer scope or earlier, said once (EC-383)                                                                                 |
| `struct.behavior.listener-threw`         | issue     | A listener of {kind} threw: {message}                                                    | a host's listener threw: the others still hear it                                                                                                               |
| `struct.data.source`                     | invalid   | One source: {problem}                                                                    | a load with no source or two (EC-244): the field names the one at fault                                                                                         |
| `struct.data.unknown-format`             | failed    | No reader for {what}: the known formats are {formats}                                    | a format given that is not registered, or one neither the extension nor the content tells (EC-52, EC-55)                                                        |
| `struct.data.unreadable`                 | failed    | The data could not be read as {format}                                                   | a reader of a registered format that could not parse the data it was given (the engine's words are the detail)                                                  |
| `struct.data.text-for-binary`            | failed    | {format} is binary: give its bytes, or its base64 text with Base64 on                    | text that is not base64-flagged given for a format read only from bytes (a pasted map)                                                                          |
| `struct.data.lazy-format`                | failed    | {format} is read by "{owner}", which could not load: {why}                               | a file of a lazy part's format whose owner the extension host could not load (EC-54, EC-220)                                                                    |
| `struct.data.unknown-source`             | invalid   | No database "{source}": {known}                                                          | `data.load-entry` with a source `config.data.entries` lacks (`field: source`)                                                                                   |
| `struct.data.no-hierarchy`               | failed    | No hierarchy preset "{id}": {ids}                                                        | a structure load naming a hierarchy preset the loads do not build                                                                                               |
| `struct.data.not-a-model`                | failed    | {format} is not a model or a topology                                                    | `data.load-trajectory` whose model's format reads neither                                                                                                       |
| `struct.data.not-coordinates`            | failed    | {format} is not coordinates                                                              | `data.load-trajectory` whose coordinates' format is not a coordinates format                                                                                    |
| `struct.data.load-failed`                | failed    | The load failed: {message}                                                               | a command a load composes failed without a specific code                                                                                                        |
| `struct.data.unknown-action`             | failed    | No load action "{action}": {known}                                                       | `data.run-action` naming no engine action of the tree's root                                                                                                    |
| `struct.data.unknown-provider`           | invalid   | No provider "{provider}": {known}                                                        | `data.load-entry` with a provider its source's templates lack (`field: provider`)                                                                               |
| `struct.data.bad-id`                     | invalid   | Not an entry id: "{id}" (letters, digits, \_ . - only)                                   | `data.load-entry` with an id that would change the template's path, query or host (`field: ids`)                                                                |
| `struct.data.no-trajectory`              | issue     | {source} entries load one by one: as a trajectory reads mmCIF only                       | `data.load-entry` with `asTrajectory` on a source not of mmCIF files (a warning; each entry loaded alone)                                                       |
| `struct.data.origin-refused`             | failed    | An engine load action is not offered to a {origin} run                                   | `data.run-action` from a `url`, `file` or `link` origin: an engine action may read around the read policy                                                       |
| `struct.data.chunk-failed`               | failed    | The loader could not be fetched: {message}                                               | the loads' lazy chunk failed to load; the next load fetches it again                                                                                            |
| `struct.data.unsupported-file`           | issue     | {name}: {format} files do not open here yet                                              | `data.load-files` with a SeqViewSpec, a script, or a format whose command is not composed; the rest load                                                        |
| `struct.data.sessions-dropped`           | issue     | Opened {name} only: a session replaces what is loaded                                    | `data.load-files` with several sessions: the first opens (EC-56)                                                                                                |
| `struct.data.mvs-dropped`                | issue     | Opened {name} only: {count} more MolViewSpec files not opened                            | `data.load-files` with several MolViewSpec files and `config.files.mvsMultiple: first`                                                                          |
| `struct.mvs.names-missing`               | issue     | Drawn with the defaults: this viewer has no {names}                                      | a MolViewSpec names a theme the plugin cannot register                                                                                                          |
| `struct.mvs.invalid`                     | failed    | Not a MolViewSpec: {message}                                                             | `data.load-mvs` of a text or file that does not parse as a MolViewSpec (EC-58)                                                                                  |
| `struct.svs.invalid`                     | failed    | Not a SeqViewSpec: {message}                                                             | `data.load-svs` of data neither a SeqViewSpec tree nor a readable `.seqx` archive (F-LOAD-8)                                                                    |
| `struct.svs.issue`                       | issue     | {code}: {message}                                                                        | a loaded SeqViewSpec's own issue, Seq\*'s code in the message: an issue of the load (F-LOAD-8)                                                                  |
| `struct.sequence.unlinked`               | issue     | No loaded structure matches {names}: linked when one loads                               | a SeqViewSpec whose complexes match no loaded structure by entry id and chains (EC-59)                                                                          |
| `struct.sequence.track-failed`           | issue     | The track "{track}" is left out: {message}                                               | an extension's sequence track whose layer threw, or a band naming a track no part provides (a warning; EC-123)                                                  |
| `struct.sequence.edit-refused`           | failed    | The sequence edit was not made: {message}                                                | a Seq\* edit refused by Seq\* (its step restored) or by the runner (the history busy)                                                                           |
| `struct.trajectory.no-frame`             | failed    | {label} has no frame {frame}                                                             | `trajectory.set-frame` past the frames                                                                                                                          |
| `struct.trajectory.no-frames`            | failed    | {label} has no frames to play                                                            | `trajectory.play` of a structure with one frame (EC-110)                                                                                                        |
| `struct.trajectory.no-box`               | failed    | {label} has no periodic box                                                              | `trajectory.set-periodic` of a structure whose frames have no box                                                                                               |
| `struct.volume.too-large`                | failed    | {label} is {size}, past {max}: stream it or load it whole                                | `data.load-volume` of a map past `config.data.volume.maxBytes` without `mode: 'whole'` (EC-352)                                                                 |
| `struct.volume.not-a-volume`             | failed    | {label} is {format}, not a map                                                           | `data.load-volume` of a file whose format is not a volume format                                                                                                |
| `struct.volume.no-entry`                 | failed    | {label} has no volume {entry} ({count} in the file)                                      | `data.load-volume` with an `entry` past the volumes of the file                                                                                                 |
| `struct.volume.color-self`               | failed    | {label} cannot be colored by itself                                                      | `volume.color-from` naming the volume itself as its source                                                                                                      |
| `struct.volume.bad-matrix`               | failed    | A transform is 16 finite numbers, not {count}                                            | `volume.transform` or `particles.transform` with a matrix that is not 16 finite numbers                                                                         |
| `struct.volume.streamed`                 | invalid   | {label} is streamed for {structure}: move the structure                                  | `volume.transform` of a volume under a structure (density streamed for it)                                                                                      |
| `struct.volume.no-server`                | failed    | No density server to stream from                                                         | `volume.set-streaming` on, with `config.volume.streaming.server` null                                                                                           |
| `struct.volume.no-density`               | failed    | {label} has no density to stream                                                         | `volume.set-streaming` on a structure the engine judges has no map (`probablyHasDensityMap`)                                                                    |
| `struct.volume.stream-failed`            | failed    | {label}'s density could not be read: {message}                                           | `volume.set-streaming` whose server's header failed (Retry: `retry: true`)                                                                                      |
| `struct.volume.bad-box`                  | invalid   | A box is two corners of three finite numbers, the first below the second on each axis    | `volume.set-streaming` with a `box` that is not (v5's static box's corners)                                                                                     |
| `struct.volume.box-view`                 | invalid   | A box's corners are the box view's, not {view}'s                                         | `volume.set-streaming` with a `box` and a `view` other than `box`                                                                                               |
| `struct.volume.not-boxable`              | failed    | {label}: the box cannot be made permanent: {message}                                     | `volume.boxify-streaming` on a structure whose density is not streamed around the focus, or with nothing focused yet                                            |
| `struct.particles.no-frames`             | failed    | {label} has no frames                                                                    | `particles.set-frame` or `particles.play` on a list read without frames                                                                                         |
| `struct.particles.no-frame`              | failed    | {label} has no frame {frame}                                                             | `particles.set-frame` past the frames                                                                                                                           |
| `struct.particles.no-tiles`              | failed    | {label} is not read by tiles                                                             | `particles.set-tiles` on a list loaded whole                                                                                                                    |
| `struct.particles.no-particle`           | failed    | {label} has no particle {particle}                                                       | `particles.focus` with a particle index past the list                                                                                                           |
| `struct.particles.targets-blocked`       | blocked   | {label} is tiled: its targets are its pack's                                             | `set-targets` on a tiled list (EC-374)                                                                                                                          |
| `struct.canvas.unknown-item`             | invalid   | No look item "{item}"                                                                    | `canvas.set` naming a section or item the look lacks (`data.allowed`)                                                                                           |
| `struct.export.bad-size`                 | invalid   | No image size "{size}"                                                                   | `export.image` with a size not offered, or under `config.export.crop.minPx` a side                                                                              |
| `struct.export.too-large`                | invalid   | {width} × {height} is past the bound of {maxPixels} pixels                               | `export.image` past `config.export.image.maxPixels`; a print size names the largest DPI that fits (EC-361)                                                      |
| `struct.export.bad-crop`                 | invalid   | A crop is a box inside the frame, at least {minPx} px a side                             | `export.image` with a crop outside the frame or under `config.export.crop.minPx`                                                                                |
| `struct.export.busy`                     | blocked   | An image is being exported                                                               | `export.image` while one runs and `config.export.queue`: `refuse`                                                                                               |
| `struct.export.effects-off`              | issue     | Turned off for a tiled image: {off}                                                      | a tiled `export.image` with an effect reaching past a tile's overlap and reading no context, once                                                               |
| `struct.export.no-hdr`                   | issue     | Saved as a standard JPEG: {reason}                                                       | `export.image` as JPEG HDR with nothing brighter than white, or on a device without half-float images                                                           |
| `struct.export.format-unsupported`       | failed    | No {format} encoder here: use png or rgba                                                | `export.image` as JPEG or WebP where the platform has no encoder (Node)                                                                                         |
| `struct.export.skipped`                  | issue     | Left out {label}: {reason}                                                               | `export.models` with a multi-model or coarse structure (left out, as v5 did)                                                                                    |
| `struct.export.nothing`                  | failed    | Nothing could be exported: {reasons}                                                     | `export.models` with every structure left out                                                                                                                   |
| `struct.session.no-server`               | blocked   | No state server is set (config.session.stateServer)                                      | `session.upload` with no server set                                                                                                                             |
| `struct.session.insecure-server`         | blocked   | The state server is not https                                                            | `session.upload` with a server not on https (a state is never sent in the clear)                                                                                |
| `struct.session.upload-failed`           | failed    | The state server answered {status}                                                       | `session.upload` refused by the server, or its state not saved                                                                                                  |
| `struct.session.not-json`                | invalid   | This state is binary (a large column): save it as a file instead                         | `session.upload` of a state written as MessagePack (`config.session.encoding`)                                                                                  |
| `struct.binding.missing-command`         | issue     | Pointer bindings skipped, their commands not composed: {bindings}                        | a host's or a person's pointer bindings naming commands the composition lacks: one issue, again when the set changes (EC-390)                                   |
| `struct.label.slow`                      | issue     | Label line "{id}" over {budget} ms {times} times: off for this session                   | a label provider past `config.interaction.labels.budgetMs` three hovers in a row                                                                                |
| `struct.pointer.hover-taken`             | issue     | "{owner}" cannot take the hover: "{by}" has it                                           | a second hover sink registered with the pointer input: refused, the first keeps it                                                                              |
| `struct.label.threw`                     | issue     | The label line "{id}" failed: {message}                                                  | a label provider threw: its line is left out of that hover, said once per provider                                                                              |
| `struct.compose.duplicate-format`        | error     | The field format "{name}" is given by "{a}" and "{b}"                                    | creation, or a lazy part's load: a field format named twice                                                                                                     |
| `struct.menu.prefix-taken`               | issue     | The menu prefix "{char}" of "{owner}" is left out: "{by}" has it                         | a menu model: a prefix's char already taken                                                                                                                     |
| `struct.menu.prefix-failed`              | issue     | The menu prefixes of "{owner}" failed: {message}                                         | a menu model: a part's `menu.prefixes` threw                                                                                                                    |
| `struct.keys.missing-command`            | issue     | Keys skipped, their commands not composed: {keys}                                        | a host's or a person's key to a command not composed (EC-390)                                                                                                   |
| `struct.keys.invalid`                    | issue     | Keys skipped, not keys: {keys}                                                           | a keys table entry that reads as no key                                                                                                                         |
| `struct.task.aborted`                    | aborted   | The task "{label}" was cancelled                                                         | `plugin.runTask` aborted: its promise rejects, never logged                                                                                                     |
| `struct.task.failed`                     | issue     | The task "{label}" failed: {message}                                                     | `plugin.runTask`'s work threw: logged, its promise rejects                                                                                                      |
| `struct.extension.failed`                | failed    | "{id}" could not load: {message}                                                         | a lazy part's load or a mount threw; what it registered is undone, the stub stays, a later use retries (EC-220)                                                 |
| `struct.extension.stale`                 | failed    | A newer version is available: reload ("{id}" could not load)                             | a lazy part's chunk is gone (a deploy since the page loaded) (EC-220)                                                                                           |
| `struct.extension.stub-mismatch`         | failed    | "{id}" does not match its stub: {problem}                                                | a lazy part loaded with a command, behavior, format, prefix or session kind its stub does not declare (EC-220)                                                  |
| `struct.extension.not-applied`           | issue     | "{id}" brings parts applied only at creation, left out: {parts}                          | a lazy or mounted extension with settings, labels, presets or load actions (a warning)                                                                          |
| `struct.place.when-threw`                | issue     | The place entry "{id}" is left out: its `when` failed: {message}                         | a place entry's `when` threw: left out, said once (a warning)                                                                                                   |
| `struct.extension.duplicate-format`      | error     | The format "{name}" is read by "{a}" and "{b}"                                           | a mount: a format id another part reads                                                                                                                         |
| `struct.extension.unknown`               | failed    | No extension "{id}"                                                                      | `plugin.extensions.load` of an id nothing composed or mounted                                                                                                   |
| `struct.extension.unmounted`             | failed    | "{id}" was removed while it loaded                                                       | a lazy part unmounted while its load was in flight: what the load did is undone                                                                                 |
| `struct.extension.in-use`                | failed    | "{id}" is needed by "{by}": remove that first                                            | the removal of a mounted extension another mounted one depends on                                                                                               |

## Errors

- **Engine errors are wrapped at the bridge** (`bridge.run(code, work, message)`, `wrapEngineError`): a coded error with
  the plugin's code and message, the engine's message as `detail`, the original as `cause`; a coded error passes through
  unchanged. An engine error log line is `struct.engine.error`; a cell that failed, `struct.engine.cell-failed`.
- **A commit's failed cell fails the run** (`commitChecked`, `models/scene-edit.ts`; `color-by`, `representation.set`
  and `.update`, the shape and component writes through `updateCellParamsChecked`; trajectory frames, models and
  assemblies and volume streaming keep the unchecked `updateCellParams`: their failures are not a property's): the
  engine logs a cell that failed and the commit resolves, so the command checks the cells it touched (those already in
  error before are not blamed) and throws `struct.properties.failed` through the catalog's message ("<theme or cell>"
  failed: the error text). In a lane run's state transaction that is all (the transaction reverts, history restores its
  checkpoint: two tree updates); outside one the commit is undone by hand (params back, created cells deleted;
  `revertOnError` drops the error text). Why: a pill "Colored by …" over a 503 says the opposite of what happened.
- **Cancellation is `aborted`** (`abortedError`), never a failure.

### Security

`struct.security.*`, issues on their source: `location-refused` (scheme, host, private network: the location and the
rule), `host-unconfirmed` (the person cancelled the prompt, or it is pending), `bound-exceeded` (what, the bound, the
size; a read's time and size too), `link-refused` (the command), `redirect-refused`, `credentials-refused` (a location
with credentials in it, EC-288). A refused read never shows the response's body. Storage: `struct.storage.unavailable`,
`struct.storage.full`, `struct.storage.dropped` (info); settings: `struct.settings.invalid`, `struct.settings.dropped`.

## Settle

`settle(options)` resolves when no source has pending work, read twice a macrotask apart. The engine has no single
quiescence signal, so each source is listed:

| Source                          | Read from                                                                                                                                            | Kind            |
| ------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- | --------------- |
| the engine's state updates      | the data and behavior trees' `isUpdating`                                                                                                            | `engine-update` |
| the engine's tasks              | `PluginContext.pendingWork` (`TaskManager` counts each run; `runningCount`)                                                                          | `task`          |
| the engine's commands           | `pendingWork` (`PluginCommandManager` from dispatch to resolve, by id; `inFlight`); named by their place in `PluginCommands` (`engine State.Update`) | `command`       |
| the focus representation        | `pendingWork` (its update after the focus is set)                                                                                                    | `focus`         |
| volume streaming                | `pendingWork` (until the last job queued has run, or the stream goes)                                                                                | `streaming`     |
| scheduled immediates and timers | `pendingWork.schedule`                                                                                                                               | `scheduled`     |
| the bridge's writes             | collected and not written                                                                                                                            | `bridge`        |
| a frame (with `frames`)         | the canvas not idle (`Canvas3D.isIdle`) or a state animation; on a manual clock settle steps it a frame (`frameMs`)                                  | `frame`         |

- The plugin passes its own sources too (its commands, lazy parts, properties).
- **Options**: `timeoutMs` (`config.settle.timeoutMs`, 30,000; `Infinity` waits for ever), `signal` (rejects with
  `aborted`), `frames` (`config.settle.frames`, true), `onTimeout` (`reject` with `struct.plugin.settle-timeout` naming
  each pending kind and label, the list on `error.pending`; `resolve` returns `{ settled: false, pending }`).
- Sources with a change signal wake the wait; the rest are read again every `pollMs` (4). Settle waits on real timers;
  under fake timers its timeout message says so.
- **A paused clock** (`StructClock.paused`, read live: a hidden page, whose animation frames never come) holds no frame:
  settle neither lists nor drives the frame and does not wait for it, so it resolves, and reports
  `struct.plugin.clock-paused` once per pause: not once per settle, again only after a settle saw the clock running. The
  DOM clock is paused while `document.hidden`.
- An abort is checked before settle resolves, so an aborted signal never reads as settled.

## Performance

| Representative                                                                                             | Budget                                                                                                                                             | Lane                                                                           | Now (Apple M4, Node, slice 1)                                                                                    |
| ---------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------ | ---------------------------------------------------------------------------------------------------------------- |
| startup, the cold process (the bundle's module evaluation and `createStructPlugin` resolved, default spec) | ≤ 1.5× the bare engine's and ≤ 400 ms                                                                                                              | heavy (`_test/startup.test.ts`; quick: `lifecycle.test.ts` creates both specs) | bare 75.7 ms, plugin 78.0 ms (1.03×); creation 4.6 and 5.9 ms                                                    |
| heap after startup                                                                                         | ≤ the bare engine's + 15 MB                                                                                                                        | heavy (same file)                                                              | bare 13.8 MB, plugin 14.1 MB                                                                                     |
| checkpoint at 10,000 cells                                                                                 | ≤ 50 ms taken; a full history's checkpoints ≤ 20 MB retained                                                                                       | heavy, quick at 900 cells (`_test/checkpoint.test.ts`)                         | 0.00 ms taken; 10 kept retain 0.04 MB; restore 19.3 ms                                                           |
| bundle over the engine, gzipped                                                                            | ≤ +175 kB minimal, ≤ +350 kB default                                                                                                               | `node packages/struct/_measure/sizes.mjs`                                      | minimal +148.5 kB (slice-6; the bound raised from +150, the author: "Raise and re-record")                       |
| every built-in keyword on 1,000,000 atoms (1CBS repeated), once compiled; again a lookup                   | under a frame (16 ms); hydrogens, non-standard 50 ms; ligand 160 ms; backbone 250 ms; sidechain 300 ms (atom-by-atom engine queries); 0.5 ms again | heavy, quick at 10,000 (`selection/_test/scale.test.ts`)                       | protein 1.2, ligand 63, non-standard 20, hydrogens 21, backbone 85, sidechain 96 ms                              |
| two `selection.toggle` runs of a residue with 1,000,000 atoms selected                                     | ≤ 3× with one atom per unit (as many units); ≤ 2 ms                                                                                                | heavy, quick at 10,000 (same file)                                             | 0.45 ms (0.77 ms with one atom per unit)                                                                         |
| a session of 2,000 cells and 20 steps: save, open, translate a v5 one                                      | ≤ 2 s each (Node)                                                                                                                                  | heavy, quick at 200 cells and 3 steps (`session/_test/scale.test.ts`)          | save 88–163 ms, open 54–79 ms, translate 74–113 ms; 225 kB                                                       |
| the hover path with its 3D write, the plugin's part (from the engine's hover event; 1CBS, 200 moves)       | its write's microtask (32 B, a change) with no listener; and one object (the event) with one                                                       | perf tier (`features/hover/_test/hover.quick.ts`)                              | 30.5 B; 160.5 B (engine stubbed); engine's highlight 940 B (a focus drawn or cleared the same); its rxjs 1,228 B |
| a preset's facts of a real structure; the catalog's builds on them                                         | ≤ 250 ms (off the frame) at 1,000,000 atoms; ≤ 16 ms                                                                                               | heavy, quick at 10,000 (`features/look/_test/build.test.ts`)                   | within both bounds (heavy lane green)                                                                            |

The startup and heap are each a fresh process of a production bundle (esbuild, Node), the bare engine's made from the
same composed engine spec, taken in turn, the best of five (startup) or three (heap); bundles and processes are heavy by
nature. The areas add their rows.

## Configuration

The core's `config.<area>.<item>` (`CoreConfig`, `src/config.ts`); each area's type joins `StructPluginConfig` and its
defaults `DefaultStructPluginConfig()` at its merge. A spec's patch is applied by item at any depth (lists and functions
whole).

**Extensions' areas** (`ExtensionConfigs`): an extension adds its area by `declare module` on that interface (video
export's `config.video`), every item optional and its defaults its own, read where used; `StructPluginConfig` has them
optional, so a host patches them as any area. Why: an extension's defaults are settings too (configurable when in
doubt), and the core's defaults never name an extension.

| Item                                                                                     | Default                                                                                                                                                                                     |
| ---------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `config.settle.timeoutMs`, `frames`, `pollMs`, `frameMs`                                 | 30,000; true; 4; 1000 / 60 (plugin › Settle)                                                                                                                                                |
| `config.views.max`, `defaultId`                                                          | 1; `'main'`                                                                                                                                                                                 |
| `config.history.limit`                                                                   | 10 steps keep their checkpoint                                                                                                                                                              |
| `config.history.maxCheckpointBytes`                                                      | 200 MB, estimated retained heap                                                                                                                                                             |
| `config.history.applyBudgetMs`                                                           | 500                                                                                                                                                                                         |
| `config.preview.maxAtoms`                                                                | 500,000                                                                                                                                                                                     |
| `config.commands.checkEffects`                                                           | on, unless a production build                                                                                                                                                               |
| `config.behaviors.maxDepth`                                                              | 8 runs deep from one occurrence (plugin › Behaviors › Origin)                                                                                                                               |
| `config.settings.overrides`                                                              | none: a host's values of the settings areas for the run, by area: over the person's kept values, under what the person sets in the run, never kept; checked (an invalid one fails creation) |
| `config.reporting.tasks.showAfterMs`                                                     | 500                                                                                                                                                                                         |
| `config.reporting.log.max`, `debug`, `mergeRepeats`                                      | 1,000; off; `'per-run'`                                                                                                                                                                     |
| `config.scene.current.rule`                                                              | `named`, `focused`, `selection`, `visible`                                                                                                                                                  |
| `config.scene.facts.lazy`                                                                | true                                                                                                                                                                                        |
| `config.scene.visibilityUndoable`                                                        | true                                                                                                                                                                                        |
| `config.scene.switch.emptyComponents`                                                    | `keep`                                                                                                                                                                                      |
| `config.component.fromSelection.maxRanges`                                               | 1,000                                                                                                                                                                                       |
| `config.camera.historySize`, `framePadding`, `headlessSize`                              | 20; 0 (a fraction of the radius, over v5's margin); 1024 × 768                                                                                                                              |
| `config.camera.transition.durationMs`, `easing`                                          | 250; `'cubic-in-out'` (never the engine's linear)                                                                                                                                           |
| `config.canvas.lookDefaults`                                                             | `'engine'` (or a look patch)                                                                                                                                                                |
| `config.illumination.exportIterations`                                                   | 128                                                                                                                                                                                         |
| `config.export.image.sizes`, `maxPixels`, `dpi`, `guardBand`                             | HD, Full HD, UHD, 8K; 268,435,456 (16,384²); 300; `'off'`                                                                                                                                   |
| `config.export.tile.overlapPx`, `maxTargetPx`                                            | 64 (a floor); 0 (the device's)                                                                                                                                                              |
| `config.export.crop.minPx`, `autoMargin`, `config.export.queue`                          | 32; 0.05 of the content box a side; `'wait'`                                                                                                                                                |
| `config.security.host`                                                                   | `'embedded'` (the app `app`, a server `node`, `testStructPlugin` `test`)                                                                                                                    |
| `config.security.app`, `embedded`, `node`, `test`                                        | plugin › Security › Defaults                                                                                                                                                                |
| `config.security.base`, `root`, `dataUrlMaxBytes`                                        | none; none; 16 MB                                                                                                                                                                           |
| `config.security.bounds.*`, `config.security.linkCommands`                               | plugin › Security › Bounds; `'safe'`                                                                                                                                                        |
| `config.persist.*`                                                                       | plugin › Persistence › Stores (sessions off, the restore's switch `core.behavior.keep-light`, `crossTab: 'reread'`, 500 ms)                                                                 |
| `config.targets.numbering`, `defaultLanguage`                                            | `'auth'`; `'pymol'` (MolScript where PyMOL is not composed)                                                                                                                                 |
| `config.targets.ambiguous`, `cache.size`                                                 | `'ask'`; 256 resolved targets                                                                                                                                                               |
| `config.selection.historySize`, `additions.limit`                                        | 10; 64                                                                                                                                                                                      |
| `config.selection.saveNamed.onExisting`, `config.selection.measureFrom`                  | `'replace'`; `'additions'`                                                                                                                                                                  |
| `config.selection.aroundRadius`                                                          | 5 Å                                                                                                                                                                                         |
| `config.interaction.clickMode`, `granularity.select`                                     | `'interact'`; `'residue'` (the selection's; the rest of `interaction` is the interaction's, `src/events/config.ts`)                                                                         |
| `config.interaction.granularity.hover`, `focus`                                          | `'residue'`; `'residue'` (plugin › Interaction › Granularity)                                                                                                                               |
| `config.interaction.granularity.measure`                                                 | `'element'`                                                                                                                                                                                 |
| `config.interaction.clickSlopPx`                                                         | 4 px; 10 on touch (`pointer`, `touch`)                                                                                                                                                      |
| `config.interaction.labels.formats`, `budgetMs`                                          | `text`, `html`, `markdown`; 2 ms                                                                                                                                                            |
| `config.interaction.labels.delayMs`, `priority`                                          | the core's 0, the extensions' 120 ms; each provider's own                                                                                                                                   |
| `config.interaction.channels.<name>.priority`                                            | hover 50, link 45, preview 40, measurement 35, search 30                                                                                                                                    |
| `config.events.doubleClick`, `doubleClickMs`                                             | `'immediate'`; 300                                                                                                                                                                          |
| `config.focus.history.limit`, `config.focus.radius`, `config.focus.frame`                | 10; 5 Å; on                                                                                                                                                                                 |
| `config.session.form`, `maxHeldBytes`, `include`                                         | `'auto'` (an archive when a file is held); 1 GiB; every level                                                                                                                               |
| `config.session.stepForm`, `fullRatio`                                                   | `'patch'`; 0.5 of the base's nodes                                                                                                                                                          |
| `config.session.encoding`, `inlineMaxBytes`                                              | `'auto'` (MessagePack past it); 64 kB                                                                                                                                                       |
| `config.session.unsavedInputs`, `keepRequestHeaders`                                     | `'asset'` (`'placeholder'`: saved "not saved"); false                                                                                                                                       |
| `config.markdown.maxAudioBytes`                                                          | 32 MB: the largest audio a description plays (plugin › Models › Audio)                                                                                                                      |
| `config.snapshot.include`, `playDelayMs`, `restoreMs`                                    | data, scene, camera; 1,500; 8,000                                                                                                                                                           |
| `config.presets.defaultRepresentation`, `defaultHierarchy`                               | `'auto'`; `'default'` (a load naming none)                                                                                                                                                  |
| `config.presets.auto.sizeThresholds`, `gapRatio`                                         | `'engine'`; 3 residues per gap                                                                                                                                                              |
| `config.presets.auto.qualityTheme`, `qualityThemeName`                                   | on; `'plddt-confidence'`                                                                                                                                                                    |
| `config.presets.applyMode`, `preview`                                                    | `'keep-mine'`; off                                                                                                                                                                          |
| `config.presets.previewBudgetMs`, `previewCoarseAtoms`                                   | 200; 20,000 (plugin › Presets › Menu)                                                                                                                                                       |
| `config.presets.saved`, `omit`                                                           | none; none                                                                                                                                                                                  |
| `config.themes.palette.default`, `legacy`                                                | `'default'`; `'standard'`                                                                                                                                                                   |
| `config.themes.swatches.extra`                                                           | white, light grey, grey, dark grey, black                                                                                                                                                   |
| `config.themes.preview.maxElements`, `budgetMs`, `cacheSize`                             | 512; 4; 256                                                                                                                                                                                 |
| `config.themes.layers.maxPerStructure`, `samePlace`                                      | 64 (a warning); `'replace'`                                                                                                                                                                 |
| `config.themes.someApplicable`, `annotations`                                            | `'listed'`; uncertainty, secondary structure, sequence, residue name                                                                                                                        |
| `config.data.providers.pdb`, `config.data.entries`, `config.data.minIdLength`            | `'pdbe'`; v5's sources (PDB: PDBe, RCSB, PDBj; PDB-IHM, SWISS-MODEL, AlphaFold DB, Model Archive, PubChem); 4 (EC-53)                                                                       |
| `config.files.mvsMultiple`                                                               | `'merge'` (the later files' steps appended)                                                                                                                                                 |
| `config.mvs.extensions`                                                                  | on (read by the MolViewSpec feature)                                                                                                                                                        |
| `config.trajectory.mode`, `secondsPerPass`, `direction`, `timing`, `targetFps`, `maxFps` | `'loop'`; 5; `'forward'`; `'fixed'`; 30; 30 (v5's)                                                                                                                                          |
| `config.data.volume.isoLevel`                                                            | 1.5 σ (`{ value: 1.5, unit: 'sigma' }`)                                                                                                                                                     |
| `config.data.volume.maxBytes`                                                            | 512 MB: a larger map is refused whole unless `mode: 'whole'` (EC-352)                                                                                                                       |
| `config.data.volume.sources`                                                             | v5's ids and order: `pdb-xray` (PDBe maps, the default), `pdb-emd-ds`, `pdb-xray-ds` (density servers, PDBe or RCSB, `dscif`); `emdb` (map files); `emd-ds`, `xray` accepted                |
| `config.volume.histogramBins`                                                            | 64                                                                                                                                                                                          |
| `config.volume.streaming.server`, `radius`, `detail`, `levels`                           | PDBe's density server (`null`: none); 5 Å; 3; 2Fo-Fc 1.5 σ, Fo-Fc ±3 σ, EM recommended                                                                                                      |
| `config.particles.playback.mode`, `secondsPerPass`                                       | `'loop'`; 5                                                                                                                                                                                 |
| `config.particles.focusRadius`                                                           | 50 Å around one particle                                                                                                                                                                    |
| `config.sequence.syncLimits.hover`, `select`, `residues`                                 | Seq\*'s `DefaultSyncLimits` (2,000 runs, 20,000 positions; 20,000 runs, 200,000 positions); 50,000 (plugin › Sequence)                                                                      |
| `config.clipping.variant`                                                                | `'pixel'` (what a cut written makes its representations cut by; or `'instance'`)                                                                                                            |
| `config.clipping.placement.minRadius`, `room`, `smallFraction`                           | 12 Å; 4 Å; 0.5 of what is drawn (plugin › Tools › Clipping)                                                                                                                                 |
| `config.clipping.placement.coneAngle`, `direction`                                       | 25 degrees; toward +Z when no camera is attached                                                                                                                                            |
| `config.clipping.keepWholeMaxAtoms`                                                      | 300: a view keeps a selection up to this size whole against a new cut by default (a chain: off)                                                                                             |
| `config.clipping.placement.slab`, `around`                                               | 12 Å: a slab's depth through a large target or everything; 6 Å: how far past the target a cut kept around it reaches                                                                        |
| `config.clipping.sameWithin`                                                             | 0.5 Å (and ~2.5 degrees): the same cut again returns the existing                                                                                                                           |
| `config.superposition.minAtoms`, `sameWithin`                                            | 3; 1e-4 (transforms within it are "already so")                                                                                                                                             |

`config.component.fromSelection.maxRanges` is read by the selection model (components from the selection); the scene
model reads the rest. Not config until something reads them (Struct\*'s TODO): toasts' severity and hold, touch's hold,
a plot's click, a label's line cut, a channel's 2D color, a lasso's level, a context restore's wait, a frame budget, a
STAR file's tomograms, re-resolving components per frame (EC-269). Why: a key nothing reads promises a behavior. A
behavior's on/off and params are not config items (plugin › Behaviors › Layers).

## Testing

- **`testStructPlugin(options)`** (`@molstar/struct-plugin/testing`): the minimal spec plus the features a test names
  (or `replace`), its config and overrides, a fixture asset manager, a manual clock, a `storage` (one area shared by
  plugins made in turn). Every test of the package uses it, never a hand-built plugin; one plugin per quick-lane file
  where the tests can share it.
- **`fixtureAssets(...names)`**: reads `data/examples/<name>` for a URL whose last segment (or `fixture:<name>`) names
  one; any other URL fails at once ("Not a fixture"). Tests never reach the network.
- **Fixtures made in code, browser-safe**: `@molstar/struct-plugin/testing-cifs` (`entitiesCif`, a 1TQN-like mmCIF) and
  `/testing-maps` (`ccp4Map`, a Gaussian blob as a CCP4 map; `densityServerHeader` and `densityServerCif`, a density
  server's header and answer: a recorded stream), re-exported by `/testing`. Why apart: `/testing` reads files (Node),
  and the stories serve these to the browser's plugin.
- **`standInCanvasHost(size)`**, **`fakeImagePass()`** (`@molstar/struct-plugin/testing-canvas`): a view with no GPU,
  its canvas keeping props and camera as Canvas3D does, its size a state a test sets; the image pass's pixels a function
  of their position with a disc of content in the middle. The plugin's and the viewer's tests attach it.
- Module state: the quick lane runs three times, one shuffled (`--sequence.shuffle`).

## Scene

`plugin.models.scene` (`src/models/scene.ts`): the scene as data, derived from the engine's data tree; the tree is the
truth, the model holds caches only.

- **Derived per changed cell.** The bridge's write of an update names the cells changed and removed; only those are
  derived again, parents first. A write it missed (a revision skipped) derives every cell. Why: the cost follows the
  change, not the scene (≤ 1 ms for one change at 10,000 cells, quick; at 100,000, heavy).
- **Nodes by the cell's ref**, so an id is stable across saves, opens and switches. A node's `parent` is the scene
  parent (plumbing skipped), its `group` its place under a structure (`components`, `other`, `entities`). Its `version`
  moves when its derivation, its transform's version or its object changes; caches key on it.
- **Who is told**: a node's state when it changes; its parent's children list (the list holds the nodes); nothing else.
  A one-cell change tells one node and one list.
- **Siblings in the tree's order**: a children list follows the engine tree's child order (each node's path of child
  indices), so a node made again (an undo, a session) sits where its cell is, not last.
- **Plain labels**: `label` is the cell's label or the kind's (a root structure: its entry id); "1CBS (2)" is the view's
  (`sceneDisplayLabels`: the second and later of one label numbered, never a label a sibling has), never stored, never
  used to address.
- **A row's `opens`** is its kind's (the command that opens its view); `fetch` says a row's service is fetching or
  failed; a lazy group's `group(id, name)` is `idle`, `pending` or `ready` with a count.
- **Tags** starting `struct:` are the plugin's own (a component's target) and kept off `SceneNode.tags`.

### Read a node

`scene.read-node { node, committed? }` (`features/scene/read-node.ts`): a node's own params and their definition
(`SceneNodeParams`, on the cell's data), what a view's form edits, committed ⊕ pending (`composeCell`: an open
transaction's value at its param path laid over, Models › Overlay), the engine's alone with `committed`; a structure
representation's definition lists the look's catalog, the choices not loaded yet in `pending` (Themes › Catalog); `null`
for a node without params; a ref that is no node is `struct.scene.not-found`. A read: safe, not recorded, no step. Why:
a view never reaches the engine, and an inspector's full form is the cell's own params. What is picked is the view's,
never the plugin's: two panes pick apart, and a host's or an agent's run never replaces a person's pick (`scene.pick` is
the canvas's: what is under a point). A param's edit is `models.scene.editParam(ref, path, update)`: a transaction on
`cell:<ref>/<form path>` sent through the kind's update command (`{ ref, path, value }`, the path dotted), each send
naming only where it parts from the one before (the deepest key; a mapped value whose case changed, whole). Why: a row
of a mapped param sets the param whole (its form path is the param's), and the command records one changed path.

### Kinds

- **A registry** (`kinds`, `registerKind`): the first kind whose `match` takes a cell makes its node; registered kinds
  are tried before the built-ins (a later one first), and registering derives the scene again. A cell no kind matches is
  plumbing and **hidden**, never an "unknown" row (`scene.describe { hidden }` lists them).
- **The built-ins** (`src/models/scene-kinds.ts`): a structure from a model or a trajectory (a root), a component (in
  its structure's Components), a structure representation (under its nearest node), measurements (roots), a volume and
  its representations, a particle list and its representations, a shape. Data, parse, trajectory, model, a conformation
  transform, the model's and the structure's custom-properties nodes (every load's): plumbing, looked through (what
  hangs from a structure hangs from its properties node); the State tree shows them as v5 does (decorators).
- `parent` is a ref, `skip-to-parent` (the nearest ancestor that is a node) or undefined (a root);
  `CellView.structureRef` is the nearest structure-kind ancestor.
- **An update command** (`update`, optional; the node's `update`): the command that edits a node's params by
  `{ ref, path, value }`, as `representation.update` does; the viewer's inspector draws the full form for a node with
  one. An extension's kind gives its own (Assembly symmetry's axes: `assembly-symmetry.set-axes`), registered from its
  `init` (`ctx.models.scene.registerKind`), gone with it. Why: an extension's node is edited where every node is, with
  no viewer code of its own.

### Visibility

- A node's `visible` is its cell's own eye (`isHidden`), committed ⊕ pending: an open transaction on
  `cell:<ref>/visible` (`models.scene.edit(ref, 'visible')`, sent as `scene.set-visibility`) is every reader's at once;
  `committed(ref)` the engine's. `scene.set-visibility`, `component.set-visibility` and `representation.set-visibility`
  set it as desired state (`config.scene.visibilityUndoable`: a commit, coalesced per gesture, or view state).
- **An entity's eye rewrites only what changes** (`contents.set-visibility`): the hidden contents are the structure
  cell's `hiddenParts` flag (each content as JSON; an older session's `struct:contents-hidden:` tag read and dropped at
  the next change), never a tag: a tag is a version, and a version on the structure marks its whole subtree `pending`
  (the tree flashed loading). A component is rewritten only when its target holds the content and its compiled type
  differs; the others keep their version. A component the hide empties clears its subtree to `ok` (core reconcile.md
  §5): its representation's row says what it is, never loading.
- **What is drawn follows every eye on the path**: hiding a structure hides its descendants' drawing without changing
  their eyes; showing it draws exactly those whose eyes are on (`features/scene/visibility.ts`, after each update). Why:
  the engine draws a representation by its own cell's eye only, and a group's eye must restore what it hid.

### Current structures

`current` by `config.scene.current.rule` (default: named, focused, the selection's, every visible); `currentRule` says
which chose; `resolveStructures(named)` answers a target that names structures. The selection model feeds the focus and
the selection's structures (`connectCurrent`).

### Facts and lazy groups

- `facts(id)` is `'pending'` until computed; a read never computes: the pass (counts, chains, entities, ligands, one
  pass over the units) runs off the frame (`schedule`, a macrotask) and is cached by the node's version. 1,000,000
  atoms: the read under 1 ms, the pass about 20 ms (heavy).
- `SceneFacts.polymerLengths` (when the structure has a polymer): the longest entity sequence of each polymer kind, the
  presets' fact (Look) for a Scene other row's `when` (ANVIL's Membrane).
- `SceneFacts.categories` (when the first model is mmCIF): its categories, the presets' fact (Look) for a section's
  `when` (SB NCBR's Charges: a file that carries partial charges).
- Facts once read stay computed: a new version (a switch, the structure's object made after the read) computes them
  again, never leaving them `pending`.
- **Entities** is a lazy group: `children(id, 'entities')` starts it (a Loading row meanwhile, EC-36), entity rows
  (`<structure>/entities/<entity>`) with their leaves under them; an expanded group is computed again for a new version.
  2,000 chains list under a frame once computed (heavy). The leaves: a polymer's and water's `chain` rows
  (`…/<label_asym_id>[ <operator>]`, each part of an id URI-encoded so a `/` or a space in an operator (a composite
  `1_555 2_555`) never splits it; v5's `B [auth A]` where the label and author ids differ), a non-polymer's and a
  branched entity's `residue` rows, one per instance (`…/<auth_seq_id><ins>`, v5's `HEM 508 | B [auth A]`). Why (the
  author): a ligand's chain told nothing, its residues are what one picks; a unit may hold several chains (the engine
  joins waters), so the pass walks chains, not units. A branched entity without a description is named by its
  saccharides (`Man3GlcNAc2`, the most first; one instance counted, never its copies or an assembly's) when each is a
  known one; each saccharide row carries its SNFG symbol (`saccharide`: the shape and colors from the engine's
  carbohydrate constants by its model's component map, a divided shape's second half the engine's secondary color, an
  unknown saccharide SNFG's flat hexagon; its name `β-D-mannose (MAN)` from the chemical component). An Entities row is
  a node a target names (`@<row id>`, Targets).
- The model's pending lazy work is a settle source (`derived`).

### Components

- **A component is a target** (a keyword, `all`, a query, an expression, a bundle, a combination), compiled into the
  engine's component cell (`static`, `script`, `expression`, `bundle`), so the engine re-resolves it when its structure
  changes. The target is kept on the cell (a `struct:target:` tag) for its text and combinations; the params alone give
  it back too.
- **No duplicates where asked**: the same structure and compiled target return the existing component, `changed: false`
  (EC-9), for `component.add { checkExisting: true }` and the commands that make a component on the way
  (`representation.set`, `focus`'s component: they rely on it, so a second run changes nothing). `component.add` without
  it adds another (v5's `checkExisting`, default false: the selection's Make component twice is two); `@<node>` naming a
  component is that component.
- **Modify** combines targets (`union`, `subtract`, `intersect`) as one flat list per operation, never atoms; a target
  already included or subtracted changes nothing.
- `@<node>` names a component (its target), a structure (all of it) or an Entities row (its entity, chain by label id
  and operator, residue by author number and insertion code, as an expression; `scene.structureOf` reads its structure
  from its id); any other ref is `struct.scene.not-found`. Why: Focus, Select, hover and the eye of an Entities row all
  take `@<row id>`, and a row is no cell (the author saw "No structure or component" on its Focus).
- Text a component reads alone: a keyword, `all`, `@<node>`, a MolScript query; other text is the target reader's.
- An empty component is kept (`config.scene.switch.emptyComponents`: `keep`) or removed (`nullIfEmpty`).

### Switches

- **A switch updates the structure cell's params in place** (`structure.set-assembly`, `.set-symmetry`; `.set-model` the
  model cell's index): the structure's id stays, the engine derives what hangs from it again: components re-resolve from
  their targets, representations and their params stay. An assembly without an id is the first one. `set-assembly` and
  `set-symmetry` take the type's own params beside it (v5's whole `type`: dynamic bonds, merge by symmetry, bonds), so a
  changed param on the same type applies; only an equal type is unchanged.
- **A hierarchy preset on a loaded structure** (`structure.apply-hierarchy { structure, preset, params? }`, v5's Source
  panel's Preset, one step): the structure's trajectory loses its models and what hangs from them, the engine's preset
  (5.x's: default, all models, unit cell, supercell, crystal contacts; an id or an alias, registered from a chunk by the
  feature's `init`) builds them again with no representations of its own, then the plugin's representation preset
  (`structure.apply-preset`, the preset's `representationPreset` else `config.presets.defaultRepresentation`) in the
  same group. The structures are new (their refs too): the result names them. One the engine lacks, or a structure
  without a trajectory, is `struct.structure.no-hierarchy`. Why: v5's detail as it was; loads keep their own hierarchy
  (`data.load-*`'s `hierarchy`).
- A transform is the structure's conformation decorator, inserted the first time, its matrix written after; reset writes
  the identity. Inserted, it takes the structure's children under it, so what hangs from a structure is made and found
  under its last decorator (`decoratedParent`: components, streamed density). Why: a moved structure's density was under
  the decorator where the streaming reads looked under the structure, and read as off. A removal takes the structure's
  plumbing up to the first ancestor holding anything else.

### Commands

Every command is desired state (EC-9: the same call twice is `changed: false`) and fails by throwing a coded error (the
catalog's `struct.scene.*`, `struct.target.*`, `struct.component.*`, `struct.structure.*`, `struct.representation.*` and
`struct.view.*` rows).

An update by path (`representation.update`, the volume and particle updates, an extension node's `update` command) goes
through one helper, `setParamPath` (`src/models/scene-edit.ts`): each segment one of the params' own keys
(`Object.hasOwn`: never a prototype's, `constructor` or `__proto__` is no param), a mapped param's `name` one of its
choices (its `params` then that choice's defaults), the leaf checked against its definition where the cell has one (a
number in its range, a select's option, a color, a boolean, …). The definition is the one the update applies with
(`currentDefinition`: the transformer's, built now over the parent's object), never the cell's kept one: a theme or type
registered after the cell was made (loaded on demand) is a choice. A refused edit changes nothing and fails with the
caller's codes: the built-ins' `struct.representation.no-path` and `.bad-value`, an extension's its own. Why one helper:
every path edit refuses the same malformed calls, a host's or an agent's as a form's.

A `representation.update` that changes the type (at `type` or `type.name`) also moves the size theme when it was the old
type's own default (its name and params): to the new type's default (a cartoon's uniform, a spacefill's or a ball and
stick's physical). A size theme chosen on purpose (another theme, or the default's params changed) stays. Why: a
switched type draws as Show as draws it (a spacefill with a uniform size drew every atom one size; the author,
2026-12-06).

| Feature          | Commands                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | Effect        |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------- |
| `data`           | (the formats' engine entries; loads are the loading area's)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |               |
| `scene`          | `scene.set-visibility` (a node, or `<structure>/components`: the group's eye), `scene.describe`, `scene.read-node` (Read a node)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | commit / read |
| `structure`      | `structure.set-assembly`, `.set-model`, `.set-symmetry`, `.set-bonds`, `.show-unit-cell`, `.remove-unit-cell` (what the eye made removed: Scene's Extras › Unit cell › ⋯ › Remove), `.update-unit-cell` (`{ ref, path, value }`: a unit cell node's params by path, v5's properties; its form edits through `editParam`), `.transform`, `.reset-transform`, `.remove`, `.apply-hierarchy` (v5's hierarchy preset on a loaded structure), `.compute-properties` (`params` by property: v5's per-property params, computed again with them); `.list-properties` (a read: the providers that apply, each `ready` also when the engine's data has it, a failure's issue, its own params; `StructurePropertyRow`) | commit / read |
| `component`      | `component.add`, `.modify`, `.rename`, `.set-visibility`, `.remove`, `.list`; `contents.get`, `contents.set-visibility`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      | commit / read |
| `representation` | `representation.set` (its `params` the type's own, a group made again for another type: v5's every param; `label` names the component it makes, `replace` removes its other types in the same step), `.update` (a path; a mapped `name` starts from its defaults), `.remove`, `.set-visibility`; `color-by` (its `params` the theme's own, likewise)                                                                                                                                                                                                                                                                                                                                                         | commit        |
| `camera`         | `camera.frame`, `.reset`, `.back` (its own history, `config.camera.historySize`), `.orient`, `.reset-axes` (v5's), `.set-projection`, `.snapshot`, `.set`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    | view / read   |
| `canvas`         | `canvas.set` (the look), `canvas.set-shown-background`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | commit / view |
| `export`         | `export.image` (a dry run: its `ExportPlan`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | output        |

- Camera moves need a view (`when`); `camera.set`, `camera.snapshot` and `camera.frame` work on the pending camera
  headless (plugin › Canvas › Camera); `camera.set-projection` edits the look's camera section (a commit, saved, undone:
  projection and field of view are the look's); a `view` other than `main` is `struct.view.not-found`.
- **The Components group's eye** (F-SCENE-2): `scene.set-visibility` on `<structure>/components` shows or hides every
  component of the structure as the components' own eyes say, and remembers nothing: what is hidden is what each
  component's eye says, so a viewer's cascading eye (viewer › Scene › Tree) and a script agree. A session saved with the
  earlier memory (a `struct:components-hidden:` tag on the structure) reads as the eyes say: the tag is ignored, never
  written, so a run's effect stays what it says. Why: a memory of what a group hid disagreed with the eyes a person
  pressed one by one.
- **Hidden contents** (F-COMP-5): `contents.set-visibility` hides an entity, chain or residue (an Entities row,
  `@<structure>/entities/<entity>[/<chain>[/<residue>]]`) or any target from every component of the structure, kept on
  the structure cell (`struct:contents-hidden:`); each component selects its target less them, so an emptied one comes
  back when shown. An Entities row's `visible` says whether it is hidden. A session saved before the label ids hid a
  chain as `<entity>/<auth_asym_id>[ <operator>]`: its chain's and residues' rows read hidden by it, and showing one
  removes it (each leaf keeps its chain's author form). Why: a saved session's hidden chains must stay hidden.
- **Hide and show** (`representation.hide`, `representation.show`: the representation feature's lazy commands, their
  code `hide.ts`): hide adds a transparency layer of 1 over the target (the looks' `representation.add-layer`; live
  parts read now, held compiled as a one-part union `expression`: a place of its own, so it never replaces a person's
  transparency layer); only the layers hide and show wrote count as hides (marked `role: 'hide'`, at 1 or a show's
  `clear`), never a person's transparency of 1 (PyMOL's `set transparency, 1`: Show leaves it, Hide hides on top). Show
  removes the hides at the target's place, and where a wider hide covers the target (their atoms meet) adds a `clear`
  one; else `Nothing hides it`, no step. One step each (a group of the layer commands: a lane run never runs another
  directly), said in words: the step "Hide 1 residue", the message "Hidden: A 23–38 · 16 residues, transparency 100 %"
  ("Shown: …"; the live selection by its words, Selection › Words, beside other kinds its atoms' count; else the
  target's), so the status toast says what was done with Undo (its layer runs quiet: one line, not "Added transparency…"
  too); a target that selects nothing is `struct.target.not-found`; the live selection holding other kinds only (a
  volume's cells) is `struct.selection.empty` with why ("Select atoms first (the selection is 4 volume cells)"): hide
  reads atoms, a volume or a shape hides from its node (its eye), since a layer has no volume cells (the bar's Hide
  greyed the same). Why layers: hide then show restores the same look, a hide never splits a component.
- **Bonds** (F-STRUCT-3): the structure cell's `bonds` choice; the `structure` feature brings the `none` and `per-unit`
  providers beside the built-in. **The unit cell** (F-STRUCT-4): the model's unit-cell shape, made the first time, then
  its eye; one cell a model, found whether a command or a preset made it (the node is `owned`, its `model` the
  structure's: Scene's Extras row shows it and Shapes does not list it again); `SceneFacts.spaceGroup` says which
  structures have a crystal cell. Its v5 properties (opacity, quality, ref, attachment, the mesh's others) by path:
  `structure.update-unit-cell { ref, path, value }` (the cell's node; one step, coalescing a slider).

## Properties

`plugin.models.properties` (`src/models/scene-properties.ts`): the engine's providers compute or fetch; the plugin adds
the lifecycle.

- **On demand**: `ensure(structure, property)` attaches through the engine's task (a settle source, `property`); nothing
  attaches on load unless `scene.behavior.properties-on-load` is on (plugin › Behaviors).
- **A status per structure**: `absent`, `computing`, `ready`, `failed` with its issue (`struct.properties.failed`,
  `.unknown`, `.not-applicable`, `.no-structure`).
- **Cancellable** (EC-263): `cancel`, or the signal of `ensure`, sets it absent at once and aborts the task; a result
  that lands after is dropped.
- **Kept by structure version**: a structure gone drops its properties; one changed (a switch) drops them and attaches
  again those that were on or attaching.

## Selection

`plugin.models.selection` (`src/selection/model.ts`, the `selection` feature): what is selected now, **view state**:
never saved, never an undo step (its commands are `view`, `safe`). Why: looking around must not cost undo steps; named
selections are the saved form.

- **The truth is the engine's atoms per structure, by unit, copy on write** (`Sel`): an operation touches only the units
  of what it applies, so a toggle costs the residue's units and a native copy of the unit map, never the selection's
  atoms; the `Loci`, bundles and counts are made when read.
- **Operations** (`selection.set` with `op`, `.add`, `.remove`, `.toggle`, `.extend`, `.all`, `.invert`, `.expand`,
  `.around`, `.clear`), each one model write, at the granularity given or the model's
  (`config.interaction.granularity.select`, `residue`); an empty result is `not-found` and changes nothing (F-SEL-4). An
  operation that changes nothing keeps the same parts (compared by identity): `changed: false`, no history entry. A
  command returns the model's kept atom count, never a count of the selection. `selection.set-granularity` turns Select
  mode on (F-SEL-2) and takes the `select` gesture only: another gesture joins when its pick reads a level at run time
  (hover with the toolbar's level sets), its level `config.interaction.granularity.*` until then; `selection.set-mode`
  is the canvas's click mode (`config.interaction.clickMode`, `interact`).
- **Toggle** removes the target when all of it is selected, else adds it; a target on a chain's copies (a band row
  standing for them) is selected where any copy has all of its part (`Sel.containsOnACopy`): a click on a residue a copy
  has selected removes it from every copy, else adds it to every copy (a row shows a residue selected when any copy has
  it). **Extend** takes the span from the last pick to the target along the structure's order unit by unit, at the
  granularity (in each unit both picks have; a unit only the target has, or no pick, the target's part alone: a pick on
  every copy, a band row's, spans on every copy), and toggles it: removed when all of it is selected, else added (v5's
  toggle-extend). Every pick and toggle sets `lastPicked`, a removal too (v5's reference), the band's clicks and Scene's
  `selection.set` too; a selection no pick made unsets it (a clear, a restore, a replace, a change `sync` makes: an undo
  or a session that gives a structure a new version). Why: the span must start from what the person picked last, never
  from a part a restore took away.
- **The Shift gesture is one** (the author, 2026-11-30: "it should be consistent across everything"): the span is the
  selection model's `extendSpan(ref, loci)`; Extend applies it and, while Shift is held (`models.hover.shift`: the
  canvas's pointer tells it, a surface without one and the viewer's keys by `hover.shift { on }`, transient), the
  hover's 3D highlight is it, on every surface (the canvas, the band, a row), so the hover shows what a Shift+click
  would add. Shift pressed or let go with the pointer still writes the highlight again. Nothing is made per move while
  Shift is not held (the hover path's allocation unchanged).
- **Additions** (F-SEL-12): the order of what was added, newest last, as exact atoms with their structure's hash,
  bounded (`config.selection.additions.limit`, 64); a set starts them again, a clear empties them, and a remove, a
  toggle off or an intersect drops those no longer selected. `selection.move-addition { index, to }` reorders them and
  `selection.remove-addition { index }` drops one from the picks only (what is selected stays: v5's history entry
  removed); both `view`, a place past the list or a `to` that is not finite is `struct.selection.no-addition`. A pick in
  words is the model's `nameOf(loci)` (`selection/names.ts`, one printer for every view naming a residue or a chain:
  v5's `lociLabel` form, the label numbering first and the author's in brackets where it differs, "ARG 108 [auth 111]",
  a chain "B [auth A]", an atom by its label atom id, "CA · ARG 108 [auth 111] · A"; larger, its address), the name
  `measurement.list` gives a point.
- **Words** (`src/selection/words.ts`, one printer: the summary's `label`, a part's `words`, a history entry's `label`,
  the status words that name the selection, `core.residue`'s line over several residues): where, then how many, in
  `config.targets.numbering` (author chain ids and numbers with insertion codes by default, as the sequence shows them):
  "A 23–38, 52–60 · B 7 · 26 residues". A range goes on only to the next number, or to the next insertion code of the
  same number (22–24 holds 23A and 23B; 23B–24): a missing residue or a jump (100, 1001) starts another, so a range
  never claims residues the structure lacks. Residues sharing one number (microheterogeneity) are one, in the range and
  the count. A non-polymer's residues of one name by it ("A 37–38, HEM 501", "A HOH 601–603"); the first three ranges,
  then "+4 more ranges". One residue by its name and chain, "ALA 23 A (8 atoms)", a ligand or another non-polymer
  residue "HEM 501 A", atoms of one residue "ALA 23 A · 3 atoms", one atom "ALA 23 A · atom CA". Several structures each
  named before their first chain (the scene's display labels, "1CBS A 23–24 · 1CBS (2) A 23–24 · 4 residues"). A chain
  carries its operator ("A (ASM-2)") only for a symmetry or assembly copy beside another copy (an operator with an
  assembly or a symmetry op, its symmetry group holding several units): a structure moved (superposed, transformed) is
  its chains as they are. The summary's `name`, a component's default name: the first range, "…" where more follow, then
  how many ("A 21… · 4 residues"; never "+N more"). **Cost**: made only when read by what draws them (the summary's
  `label` and `name`, a part's `words`, the bar's state are getters), each kept with the numbering it was made in and
  made again in another; a walk of the residues (a residue's end found by search, never its atoms), each unit's runs
  kept by `Sel` as its counts are (a toggle walks the units it touched); the hover's walk stops past the ranges it names
  ("A 1–5, 7, 9 · more ranges · 120 residues", the count the target's), kept per loci. Why: a count alone ("16
  residues") does not say where; the ranges do.
- **Clear's icon** (`selection.clear`, and every view's clear of the selection): `square-dashed-x`, a dashed outline
  crossed out; a close stays `x`. Why: an "X" for Clear reads as a close.
- **The history**: a set, a replace (invert, expand, around) or a clear of a non-empty selection keeps the one before,
  newest first (`config.selection.historySize`, 10; 0 off); `selection.previous` restores the newest,
  `.restore { index }` any, the current one taking its place.
- **`asTarget()`**: an address list in author numbering (whole residues as ranges, partial ones by atom name) when it
  reads back to exactly these atoms in each structure; else exact atoms with the structure hash (past
  `config.component.fromSelection.maxRanges`, a chain id in two units, coarse units; EC-274).
- **Structures change** (one model write): a structure gone leaves the selection, its additions and its history entries
  (EC-273). A new version keeps the atoms by unit when every unit is there again with the same model and invariant id (a
  property, a representation); else (an assembly or a symmetry switch: new units) it re-resolves from the address the
  atoms printed as before the switch, and drops them past the range limit.
- **Reactions** (`src/selection/reactions.ts`, each one named trigger and effect): the selection follows its structures;
  its atoms are written to the engine's selection manager and marks once per frame, only the structures that changed and
  those with a representation the engine made, recreated or rebuilt since (the bridge's `representations`), always from
  the plugin's selection, never the engine's; on a view attached (again) every select mark is cleared and every
  structure's written (what changed while detached reached no canvas; a settle source while pending); the scene's
  current structures follow the selection's and the focus's.

### A selection of any kind

The selection holds parts by node, one kind per node (`models.selection.nodes`, beside the structures' atoms): a
volume's (cells, a segmentation's segments, or the whole volume: the engine's `Volume.*.Loci`), a shape's (groups per
instance, or the whole shape) and a particle list's (`Particle.Loci`); a streamed density is its own node. Why: v5 drew
a volume's or a shape's selected parts but kept only structures, so no action read them and a rebuild lost them.

- **In**: a command takes `part` (a `NodePart`, plain JSON:
  `{ node, cells | segments | groups | particles, instances }`, indices as numbers or inclusive `[from, to]`; none: the
  whole node) in place of `target`, exactly one (`selection.set`, `.add`, `.remove`, `.toggle`, `.extend`; else
  `struct.target.unreadable` on `target`; a node of no such kind `struct.scene.not-found` on `part`), at its kind's
  level (`level`, else the model's). A `Target` stays atoms: named selections, `asTarget()`, components and layers are
  structure parts.
- **Levels**: one kept per kind (`models.selection.levels`, `selection.set-granularity { kind, level }`): Volume `cell`,
  `segment`, `whole-volume`; Shape `group`, `instance`, `whole-shape`; Particles `particle`, `whole-list`; each kind's
  default its finest, structures' `config.interaction.granularity.select` (`granularity` is structures'). A level of
  another kind is `struct.selection.bad-level` on `level`. The engine's `Loci.Granularity` applies them (@molstar/model
  model.md, Granularity).
- **An adapter per kind** (`src/selection/kinds.ts`, a chunk of its own loaded at the first such part: a session that
  selects atoms only never loads it), its sets per instance half-open ranges (`@molstar/core`'s `HalfOpenRanges`: a
  whole volume less a few cells is a few intervals, never a cells-sized array), a part's indices checked against its
  data and never expanded (past it: `struct.selection.bad-part`): made from a `NodePart` at a level, union, subtract,
  contains, toggle, extend (the span from the last pick on the node in one instance: cells, groups and particles by
  index), count in words ("14 volume cells", "3 shape groups", "1 shape", "12 particles", "1 particle list"), the whole
  node, remap on a rebuild, only on the same data (a volume's cell array itself, a shape's source and group count, the
  list's own remap; else dropped as with a removed node: other data of the same size means other cells or groups). Two
  volume parts at different levels meet as cells.
- **The same rules as atoms'**: view state; `set` replaces the whole selection (atoms and every node); `clear`, the
  history and `previous`/`restore` cover every kind (an entry keeps both); a node removed drops its part and its history
  entries; `selection.all` and `.invert` act within the kinds selected (a node's whole or its complement; atoms when
  atoms are selected or nothing is); `.around` and `.expand` read every part: Around adds the atoms of every structure
  in scope within the radius of a node's part's bounding sphere (the part kept; `selection/around.ts`: a sphere that
  bounds nothing, an empty part's, skipped; by unit, one the grown sphere misses skipped, one it covers taken whole,
  else the unit's own lookup), Expand's `structure` makes a node's part its whole node, its atom levels over other kinds
  only `struct.selection.bad-level` ("No residues in 4 volume cells: …"; a level in its words, never its id plus an "s":
  `LevelWords`).
- **The summary by kind**: `label` every kind ("A 10–11 · 2 residues · 14 volume cells · 1 shape", Words), `atoms`
  (their count, "2 residues": the sentences that say what an action reads) and `others` apart, `kinds`, `nodes`, `empty`
  (nothing of any kind). A structure reader over a selection of other kinds only is `struct.selection.empty` saying why
  ("Select atoms first (the selection is 14 volume cells)", `noAtoms()`).
- **Who reads what**: Color, Show as, a component, Superpose, Move, Measure's atoms and the sequence band read atoms;
  `clipping.add`/`.representations` with the live selection place from every part (a node's part by its bounding sphere,
  through its node's representations), `camera.frame` and `focus.set` frame every part (focus draws surroundings of
  atoms only; a selection of other kinds only is framed, never focused).
- **Picks**: a canvas click on a volume, a shape or a list carries its node's part (`partOf`: the representation drawing
  the picked data, then its first ancestor of that kind; a measurement is no such node), finest; the selection bindings
  run with `{ part }`, no other command does (Interact's plain click on it does nothing, v5's).
- **Marks**: a node's part is marked through the engine's select manager (its node unmarked whole, then the part: v5's
  mark of any loci), once a frame with the atoms', again on a new representation of the node; its color the look's (the
  contrast is sampled on atoms).

### Marks

**An option, off by default** (a runtime adaptation is an option the person turns on; the author, 2026-12-01: "Yes, off
by default"): the look's `marking.adaptive` (Settings › Marking, "Adapt the selection color"; the look's own item, no
Canvas3D prop, kept across the engine's writes of the view's props; absent in a look saved before it: off). Off, the
mark is the canvas's `selectColor`, `selectEdgeColor` and `highlightColor` exactly as set (no `shownMark`). Why: a
configured value is drawn as set; the adaptation replaced the person's colors unasked. On, what follows.

The selection's mark keeps its contrast on any color (`src/selection/mark.ts`, `selectionMarkContrast`, a reaction in a
chunk of its own loaded at the first selection, settle waiting for the load, a failed load caught and tried again at the
next selection: the start bundle does not carry it): on the selection's atoms, an engine update or the look, once a
microtask (a settle source while pending), up to 24 selected atoms are sampled in every visible representation drawing
them (the representation's color theme under its overpaint layers, the last layer holding the atom wins); the look's
selection color is kept when its hue (CIE LCh) is at least 60° from every sampled color's (`MarkHueGap`; a grey, chroma
under 20, takes any hue), else the first of amber, sky blue, orange red, violet (`MarkAlternatives`) that is, else the
farthest; the edge is that color darkened (the look's own edge when the look's color is kept). Why the hue, not a color
distance: the tint moves a color toward the mark's hue, so a near hue is lost whatever the lightness (the engine's green
on 1CBS's teal cartoon is far in Lab and still unseen, the walk of 2026-11-27); why resolved, not one fixed color: any
fixed hue is lost on a part drawn in it. The alternatives are apart from each other and from the highlight's pink. **A
selection the person colored** (every sample under an overpaint layer) is marked by its outline only (no tint): the
color they chose reads at once under the mark, and a new selection is tinted again. Why an outline and not the mark
cleared after Apply: the selection stays seen and stays the target of the next action (Show as, Hide), as v5 kept it;
the tint was what hid the color. The result is drawn over the look (`models.canvas.shownMark`, plugin › Canvas › Look
and device): never saved, no undo step, the look keeps its own; none when the look's reads.

### Channels

| Channel   | Owner                        | Set by                                 | Saved, undone        |
| --------- | ---------------------------- | -------------------------------------- | -------------------- |
| selection | `models.selection`           | `selection.*`                          | no (named: yes, yes) |
| focus     | `models.focus`               | `focus.set`, `.again`; a switch clears | no                   |
| hover     | `models.hover` (interaction) | the canvas, `hover.set`                | no                   |

Each surface binds the same models; a host reads and sets them through the same commands.

### Named

A **named selection** is a committed target: `selection.save-named { name, target? }` stores the selection's
`asTarget()` (or the target given, its live parts read now) in the `selections` checkpoint level, a `commit` (undone by
Undo); `selection.apply-named` selects it again (`view`); `selection.remove-named` removes it (`commit`). Saving under a
name in use replaces it (`config.selection.saveNamed.onExisting`: `replace`; `suffix` names it "Ligands (2)"). A named
selection that selects nothing here is `not-found` by its name and kept (EC-271). Its name reads as a target, and inside
PyMOL text. There are no "groups": a named selection is the group.

## Focus

`plugin.models.focus` (the `focus` feature): what is looked at closely, **transient**: never saved, never undone (a
story step keeps the camera and a component instead).

- `focus.set { target, surroundings | radius (v5's: 1–10 Å by 1), frame, showInteractions (on, as v5) }` resolves the
  target in every structure it selects atoms in (EC-72: each focused, its surroundings drawn in each, framed together;
  the message says how many), writes the engine's focus (one structure's loci, the others in the entry's `more`), names
  it as v5's focus did (`label`: `REA 200 | A`; in several, each structure's as Scene names them, three at most and "and
  N more structures"), and frames the camera when `frame` (`config.focus.frame`, on; `config.focus.radius`, 5 Å). Why
  each: the author (2026-12-02), asked whether a selection across structures focuses one part or is refused: "should we
  create focuses for both structures then?" A focus moved to other structures empties the drawing in those left. The
  same again changes nothing (F-FOCUS-1). The same target with other options refocuses without framing, unless it turns
  `frame` on: why, the inspector's options change the drawing, and the camera stays where the person put it (framing
  again is `camera.frame`). What is stored is what it selects, never the live selection nor a node's ref: a `@<node>`
  target is stored as the node's own target (a structure's all, a component's selection; `targets.snapshot`). Why: a
  rebuild replaces a component's ref, and what reads the focus later (`focus.again`, the `focus` target, a layer's live
  target) said "No structure or component".
- `add`: the target joined to what is focused (a union of the two), when it is in the focused structures (v5's
  shift-click); in another structure it is focused alone.
- The focused structure (`focus.structure`, the first of `focus.structures`) is the current rule's `focused` (plugin ›
  Scene › Current structures).
- The history of foci (`focus.history`, `focus.again`) is forgotten by `session.clear` (a checkpoint level that only
  resets: `CheckpointLevel.reset`), kept when a structure is removed (its undo reads them again). Why: a target written
  as an expression has no structure ref, so one kept from the old session matched atoms of the next one's structures and
  showed under Recent.
- **History**: recent foci newest first, deduplicated, bounded (`config.focus.history.limit`, 10);
  `focus.again { index }`, `focus.history`.
- **On a structure change** (EC-276): any of its structures gone or switched, the focus clears (the model's), its
  history entry kept; a switch keeps its target as `focus.lost`, which `focus.behavior.on-switch` (off) focuses again
  after the switch and after its undo or redo.
- **Entries** (`focus.entries { structures? }`, `read`): v5's focus menu's entries per current structure, each a bundle
  target (its exact atoms on the structure's version): a BIRD molecule per chain, a non-polymer per residue instance
  (two HEM copies, two entries), a branched entity (carbohydrates) per residue, polymers not listed (a chain is focused
  from Entities). Labelled as v5 (`HEM 201 | B`, the operator when the symmetry group has several units, the entity's
  name first when it has one entry); an entity of 2000 entries or more is left out. Computed on the call, once per
  structure version: a list nobody opens costs nothing.
- `focus.keep` makes the focus a component (its surroundings as an `around` target), a `commit`.

### Escape

`focus.escape` (`view`, Escape by default: `DefaultKeys`, global, so the canvas's keys and a focused viewer's reach it):
the focus cleared, else the selection, one a press; nothing to clear is unchanged and says nothing. It is the last rung
of the viewer's Escape order: a tool's behavior takes Escape on the canvas first (`tools.behavior.canvas`, a nearer
scope), the viewer's overlays before the keymap. Why a command in the keymap, not a key behavior: Help lists it and a
person can remap it as any key, and no other key behavior is reported shadowed on every press. Why the focus first and
the selection on the next press: one press, one rung; the focus is what a click made, the selection what the person
built.

### Surroundings

`focus.behavior.surroundings` (category Focus, on in the default composition; the minimal has no focus): the focused
part and the residues around it drawn by the engine's focus representation behavior (v5's), registered from a chunk of
its own once on. The author (2026-11-26): "it should be a configurable optional behavior again"; why: v5 drew the
surroundings, and a host or a person who wants the focus without them switches it off. Its params are v5's (the
target's, the surroundings' and the interactions' representation groups, excludeTarget, ignoreHydrogens and its variant,
ignoreLight, material, clip, interior, animation), from the engine (plugin › Behaviors › Composed); the focus's options
give the radius and the interactions (the engine's Interactions part registered once asked for). Both engine behaviors
are registered while a focus exists: a clear takes them down (as off does), the next focus registers them again; why, v5
shows no interaction line without a focus. The Interactions part's label provider costs a hover move nothing: the
engine's label manager labels a highlight only for an observer of its event or a read of its value, and the plugin reads
the providers itself when a label is read (`engineLabels`; plugin › Performance). The behavior is the switch and its
params; the drawing follows them and the focus as the feature's model keeping itself true (plugin › Behaviors › What is
not a behavior), each change one engine update counted by settle, a failure said (`struct.focus.surroundings-failed`)
and the next change drawing again; off removes it; the feature's disposal awaits it before the engine goes. Its cells
are transient (plugin › Engine › Transient cells). An engine focus representation someone else composed (an extension's)
draws instead: this one stands aside and touches none of its cells; an Interactions behavior already there is reused.
v5's defaults: the radius 5 Å, 1–10 by 1, the interactions on, the Interactions part's own (its tooltip on).
`focus.keep` still makes a real component. **Valid defaults**: the interactions' group defaults to the interactions
representation, an option only once registered; the params' reading registers it and its color theme first (once per
engine; the registries count, so the Interactions part's own add and remove leave them). Why: the defaults failed their
own check without the Interactions part (Settings' edit refused).

A focus reaches the engine's listeners once: the surroundings behavior just made draws the focus it is given when it
subscribes, so no entry is emitted again after it (the density stream's box reads an equal entry twice as a click to
clear it); a change of its components (interactions turned on) emits the current entry again to draw what the engine's
update did not make; a change of its radius or other params does not. Why: `focus.set` once emptied "Around the focus"
density.

## Measurements

The `measurement` feature: a measurement addresses its atoms **by bundle and structure** (exact atoms, never a query),
made by the engine's measurement manager as scene nodes (`measurement`) in their own group.

- `measurement.add-distance`, `.add-angle`, `.add-dihedral` take their points (`a`…`d`), each a part in one structure
  (an atom, a residue, a chain: the measurement is between the parts' centers, as the engine's manager measures any
  loci); without points they measure from the selection's additions, the last 2, 3 or 4, each one addition
  (`config.selection.measureFrom`: `additions`; `additions-or-range` lets a distance take a single range's first and
  last atoms). Else `struct.measurement.needs-atoms` ("A distance needs 2 atoms"). Why: a range has no order the person
  chose; a residue pick is one point.
- `.add-label`, `.add-orientation`, `.add-plane` take a target, the selection by default.
- The same kind over the same atoms returns the existing one, `changed: false` (F-MEAS-2).
- `.set-visibility`, `.remove` (with its atoms' selection cell), `.list`, `.set-options`, all `commit` but `list`
  (`read`).
- **Read** (`read.ts`): `.list` gives each measurement its `ref`, `label`, `kind`, `value` ("3.42 Å", "109.47°": a
  distance in its own unit; none for a label, orientation, plane), `points` (each its structure, its name in v5's form,
  "CA · ARG 108 [auth 111] · A", "REA 200 · B [auth A]" (`nameOf`), and its exact atoms as a target), `visible`, and
  `style`: its own options (v5's per-measurement params) as values and the engine's definitions relabelled, the kind's
  `MeasureStyleKeys` in order (distance: Label text, Unit, Text color, Text size, Line color, Line width; angle,
  dihedral: Label text, Text color, Text size, Color, Line width; label: the text three; orientation, plane: Color,
  Size). Why one read: a view lists, names and edits from it without the engine.
- `.set-options { values }`: every measurement's (the manager's `distanceUnitLabel`, `textColor`, as v5's options);
  `{ ref, values }`: that measurement's own, merged into its params, one engine update. An option the kind has not is
  refused before anything runs (`invalid`, `field: 'values'`, `struct.measurement.no-option`), and so is a value its
  definition (the engine's, or the manager's two) refuses: a number out of its range, text where a number goes, a color
  that is not one (`field: 'values.<name>'`, `struct.measurement.bad-value`). It coalesces: a gesture's runs (a slider's
  drag) are one step.
- An update the engine fails (a label with no font in Node) is `struct.measurement.failed`, never reported as made.
- `measurement.add { kind, targets? }`: one entry for the six `add-*` (a view's one form): the targets in order (a point
  each, or the one target), else the selection's as each `add-*` reads it; a count that is not the kind's is refused
  before anything resolves (`invalid`, `field: 'targets'`, `struct.measurement.needs-atoms`).
- **Tool** (`tool.ts`, `plugin.models.measureTool`: kind, needs, picks): `measurement.start { kind, from? }` (a first
  pick: "Measure from here"; a new start ends the one in progress), `measurement.pick { target }` (exact atoms of one
  structure, any part: a point at the centre of its bounding sphere, as `measurement.add` and v5 measure; a pick that
  cannot count yet is the tool's status, "1 of 2 picked", never an error), `measurement.cancel`; all `view`, unrecorded,
  no step. The last pick runs `measurement.add` as the pick runs (a group joined by its signal: inside a group, that
  group's step; its origin), its own step (an undo removes it); the picks go once it is made, and a failed add fails the
  pick with its code, the tool keeping the picks before it. A pick of a structure gone is dropped (the tool waits for
  another). Escape on the canvas scope ends it while it measures (`measurement.behavior.tool-keys`; otherwise the key
  goes on: the viewer's ladder). Picks are commands: nothing runs per pointer move. On the canvas it is the `measure`
  tool (plugin › Tools › Tool mode): its clicks are its picks. Why commands: a view's own pick (`scene.pick`), a host
  and a test pick the same way.

## Tools

The default spec's tool features: `shape`, `clipping`, `superposition`, `state-tree` and `move` (the Selection panel's
Move and Scene's Move… need it). None is in the minimal spec (its size bound), and each command is in the conformance
suite (its own test lists the cases). Amendments to the command table, each a small one the features need:
`shape.transform` and `shape.reset-transform` (F-MOVE-1 moves a shape: the table had `volume.transform` and
`particles.transform` only), `clipping.keep-whole { target? }` (the atoms kept: the selection by default),
`superposition.*` take `targets` (what each structure contributes) and answer a `SuperposeResult`, `state.*` accept a
selector where a ref goes.

### Tool mode

A **tool** claims the canvas's clicks while it is on (`src/features/tools/`, the `tools` feature's:
`plugin.models.tool`, `ActiveTool`: id, title, hint, level, args). A part declares its tools (`StructFeature.tools`,
`StructTool`: id, title, `hint(args)`, `status(args)` (what it has so far, live: the active tool's chip), `modes` (an
arg's values, chosen on the chip: `tool.set` again with that arg), `granularity`, and the commands it runs:
`start(args)`, `pick(target, args)`, `end(args)`); a lazy extension's are not applied at run time (said, as its labels).
Why one feature: one tool at a time whoever declares it. Why the default spec's, not the core's: the minimal plugin
declares no tool, so it carries none of this (the minimal bundle's bound); the pointer input, the bindings and the
dispose read `models.tool` as optional, and `measurement` depends on `tools`. The `tool.*` runs are a lazy chunk
(`tool-runs.ts`, plugin › Commands › Lazy).

- `tool.set { tool?, args? }` turns one on: none named, the last one on (else the first declared), its args the tool's
  last (the M key; "Measure from here" keeps the kind); on already as asked, `changed: false`; the one on ends first
  (its `end`), then its `start` (a start that fails leaves no tool on); a tool no part declares is `struct.tool.unknown`
  (`data.tools`: those composed). `tool.clear` ends it (nothing on: `changed: false`). `tool.pick { target }` runs its
  `pick` (no tool on: `blocked`). All `view`, unrecorded, no step; `set` and `pick` declare `queues` (a pick may make
  what the tool makes: a measurement, its own step). A tool's command runs as the tool's run does (origin, signal:
  inside a group, the group's); its failure is the run's, with its code, else `struct.tool.failed`.
- **The canvas is the tool's** while it is on (`tools.behavior.canvas`): a canvas click on something runs `tool.pick`
  with its target, whatever the modifiers, and never a double click's (the pointer input counts each click alone); the
  pointer bindings yield every canvas gesture (plugin › Events › Bindings), so a tool's clicks never change the
  selection or the focus (EC-345); a click on nothing does nothing. The target is made at the tool's level
  (`config.interaction.granularity.<granularity>`; the selection's when it names none). Escape on the canvas runs
  `tool.escape`: what the tool is doing cancelled first (its `escape`: a drag), else `tool.clear` (the first rung of the
  viewer's ladder); other surfaces keep their bindings.
- **The measure tool** (`measure`, the measurement feature's): `tool.set { tool: 'measure', args: { kind } }` (distance
  by default) starts the kind (`measurement.start`); a pick is `measurement.pick`, or after a measurement was made a
  `measurement.start { kind, from }` of the next; picks at `config.interaction.granularity.measure` (element); its modes
  are its kinds (distance, angle, dihedral, label: the chip's strip and the toolbar's menu, another kind starting
  again), its picks counting to the kind's need; its end cancels the picks made (`measurement.cancel`); a
  `measurement.cancel` from elsewhere turns the tool off too.
- **Origins**: the `tool.*` commands are not `safe`: a link never runs one (a refused run); a person, a host or a script
  (an agent) does. **Disposal**: a tool on ends first (its `end` runs), before the runner stops. Its hint: "Click two
  atoms for a distance"; its `status` the picks so far ("1 of 2 picked").

### Shapes

`shape.*` act on the `shape` nodes: a representation of a shape provider (a mesh loaded on its own, MolViewSpec
primitives) or a structure's unit cell. `set-visibility` is the eye, `update` a shallow merge into the representation's
params (an unknown key is `struct.shape.no-param`; a drag coalesces), `remove` takes the cell and the plumbing up to the
first ancestor that holds anything else (a unit cell leaves its model). `transform` and `reset-transform` write the
engine's `TransformShapeProvider` decorator under the provider, made the first time and updated after (so the
representations under the provider keep their refs); a shape with no provider (the unit cell) is
`struct.shape.not-movable`. Why: the engine's own decorator is the record, as a structure's conformation transform.

### Move

The `move` feature (in the default spec; none of it in the minimal): a model moved by hand or by numbers, through its
own transform decorator: a structure's conformation transform (`structure.transform`), a component's
(`component.transform`, `component.reset-transform`: the same decorator between the component and its representations,
v5's transform on any structure node; a representation added to a moved component goes under it: the engine's builder
applies under a node's last decorator), a shape's `TransformShapeProvider` (`shape.transform`), a volume's
`VolumeTransform` (`volume.transform`), a particle list's `TransformParticleList` (`particles.transform`). The move area
adds no state of its own: the engine's decorator is the record. Why: one record for a move by hand, by v5's transform,
by a file or a session. The definitions load at start; the runs (`area-run.ts`) and the handles (`handles.ts`, the
gizmo's transform handles) are chunks loaded by the first run and the first model shown with a canvas (plugin › Commands
› Lazy).

- **Pose** (`pose.ts`): a rigid move is a turn about the model's center as loaded, then a move,
  `M = T(position) R T(−center)`: `position` is where the center is now (Å), `rotation` the turn about it (an axis and
  degrees, read as 0–180°; no turn: about +Z, 0). What a matrix has beyond a rigid move (a scale or shear given as v5's
  matrix) is kept under a new pose. The center: a structure's boundary, a volume's grid, a list's particles; a shape's
  is known once drawn (its representation's bounds, its matrix taken back).
- **What can be moved** (`move.list`: `ref`, `kind`, `label`, `pose`; read): the structures, each followed by its
  components ("Ligand of 1TQN": each moves apart from it), the shapes with a provider of their own, the volumes loaded
  on their own, the particle lists not read in tiles. Refused, said why (`struct.move.not-movable`): a kind whose
  transform command is not composed, a volume streamed for a structure (`volume.transform`'s own refusal, found by a
  structure or model above the volume; its structure named: "move the structure"; a streamed density's `density` and
  `density-channel` nodes alike, EC-102), a shape without its provider (a unit cell), a list read in tiles, a shape not
  drawn yet. Why the streamed volume: streamed density is fetched for the structure in its frame, a region at a time;
  moved apart it no longer fits, and what is fetched next is placed by the structure.
- `move.pose { ref }` (read): the pose, the center, the matrix (16 numbers, column-major: v5's).
- `move.closest { target? }` (read; the selection by default): the closest movable node holding every atom of the target
  in one structure, the smallest component holding them all, else the structure; none past one structure. Why: a ligand
  selected moves its component, not the protein (decided by the author, 2026-11-30).
- `move.set { ref, position?, rotation?, matrix? }`: a pose (what is not given stays) or v5's matrix from as loaded (not
  beside a pose); `move.nudge { ref, by?, turn? }`: a move by `by` (the scene's axes) and a turn about the center as
  placed now; `move.reset { ref }`: back to as loaded (the kind's reset; a volume's the identity). Each writes through
  the kind's command in a group joined by the run's signal: one step; `set` and `nudge` coalesce (a drag of a number
  with a `gesture`: one step); the same place again is `changed: false`. Numbers that are not a pose (not three finite
  numbers, a zero axis, an angle not finite, a matrix not 16 numbers or beside a pose) are refused before anything runs
  (`invalid`, its `field`, `struct.move.bad-pose`).
- **The handles** (`handles.ts`, on the gizmo library as the clip handles are): Blender's move and rotate gizmo
  (`transformHandles`, no scale: the center moves in the screen's plane, an arrow slides along its axis, a square in its
  plane, a ring turns about its axis, the grey circle rolls, the area inside turns freely) at a fixed size on screen (90
  CSS px an arrow: a large model's are not off screen, a small one's not too small to grab), in the model's frame (its
  center as placed, turned as now). A drag's preview moves the model's own representations as drawn (their transient
  `previewTransform`: on the GPU, nothing rebuilt; not another kind's under it, a volume streamed for a structure), its
  release one `move.set { ref, matrix }` (one step), the canvas's frames held until the state has it (rebuilt still
  carrying the preview it would show moved twice). What the drag is on changing in the state (an undo, another edit)
  cancels it. `plugin.models.move.active` is the node they are on (`MoveTarget`: its `kind` and the commands that write
  its matrix), `dragging` while a handle is dragged; `move.start { ref }` (what `move.pose` would refuse is refused) and
  `move.end` set it (`view`; headless the tool is on and nothing is drawn, as the clip tool's); a node removed clears it
  and ends the move tool.
- **The move tool** (`move`, plugin › Tools › Tool mode): `tool.set { tool: 'move', args: { ref } }` starts
  (`move.start`) and shows the handles while it is on; its canvas clicks are its own and do nothing, so a click on a
  handle never focuses nor selects; Escape cancels a drag first (`move.cancel-drag`), then ends it; Done or another tool
  ends it (`move.end`). Its hint: "Drag an arrow or a ring to move or turn the model".

### Clipping

A cut is a clip object (`@molstar/core/util/clip`) written into the `clip` params of the representations it cuts; the
engine's tree is the record, so a clip set by code or a file lists too. Equal objects on several representations are one
cut, addressed by its `tag` (`clip-<id>`: the `ref` of every `clipping.*` command; an untagged one is `cut-<n>`). The
engine's own "clip everything" objects are no cuts. The code (`features/clipping/`): the commands and the feature in
`index.ts`, the placement (`clipping.add`) in `add.ts`, the kept-whole part in `keep-whole.ts` (over `kept.ts`'s
layers), what they share (the cuts, the representations, the one commit a step writes) in `context.ts`.

- **Shapes**: a plane, a sphere (an ellipsoid: its three sizes the scale's, turned by its rotation; round when placed),
  a box, a cylinder (elliptic: its diameters the scale's x and z, its height y; round when placed), a cone (round: its
  half angle alone). Why: the shaders cut so, so a scale set by code or a file cut another volume than was drawn.
- `clipping.add { target?, node?, everything?, types?, keepWhole?, params? }`: placed from the target's atoms (`node`:
  the representations under a node, a volume's too; `everything` or no target: every one; `types` narrows them) seen
  from the camera (`config.clipping.placement`): a sphere or a box around a small target with room, a window toward the
  viewer into a large one, a plane through the center facing the camera, a cylinder a shaft along the view. The same cut
  again (within `config.clipping.sameWithin`) returns the existing, `changed: false`. `keepWhole` keeps the target's
  atoms whole against it (a node or everything: nothing kept, said). A representation at the engine's 16 clip objects is
  `struct.clipping.full`. `place` makes a cut that keeps a part (inverted: what is outside is cut away): `slab` a box
  through the target's center facing the viewer, as deep as a small target and its room (else `placement.slab`), as wide
  as everything drawn from there; `around` a sphere on the target reaching `placement.around` past it (a ligand's
  pocket; `params.shape` another closed shape there, a box, a cylinder or a cone, sized as the sphere; a plane has no
  inside: `struct.clipping.bad-params`). A slab's `params.shape` other than a box is `struct.clipping.bad-params`; the
  other params apply over the placed cut (`invert: false` makes a slab cut its slice away). `drawn { from, to }` (the
  press and the release of a view's draw gesture, CSS px of the canvas; `draw.ts`) places a cut of `params.shape` drawn
  on the view: its depth the engine's depth pick under the press (`asyncIdentify`'s position: the nearest drawn surface
  there, what `scene.pick` reports), else a camera-facing plane through the middle of what is drawn; in the camera's
  frame there a box is the rectangle extruded along the view `placement.slab` deep, a sphere the press and the drag's
  radius, a cylinder a shaft along the view through everything, a cone opening toward the viewer from the press (each
  keeping its inside, as the gesture's outline shows), a plane the dragged line with the view direction (the side its
  normal points to cut away); the other params apply over it; one step. No view attached: `struct.view.none`. `around`
  with `everything`, or with no target nor node, is refused (`invalid`, why: it would keep everything). The commands
  need something loaded, a structure or a volume (their own `when`, not `loaded-structure`: a map loaded alone is cut,
  Clip this… on its row); nothing loaded, `blocked` (`struct.command.nothing-loaded`). Why one box for a slab: one cut,
  one row, its depth one knob; two planes would be two rows that move apart.
- `params` (`CutParams`, also `.update`'s, only what is given changes): `shape`, `invert`, `position`, `normal` (turned
  there by the shortest turn from where the axis points, so the other axes turn little; `direction` its older name),
  `rotation` (axis and degrees), `twist` (about the axis, after `normal`, measured on the local +X), `scale` (three
  sizes), `size` (every size at once), `angle` (a cone's, 1–89°), `representations`. Vectors are three finite numbers (a
  size positive, a direction not of length 0), angles finite: else `struct.clipping.bad-params` with its `field`.
  Another shape keeps place, direction, twist, the three sizes and the flip; from a plane or a cone it is sized from
  what it cuts.
- `.apply { ref, representations, on }`: the cut on or off those representations, one step; never off every one
  (`struct.clipping.last-representation`: remove it instead). `.update`'s `representations` is the whole set at once.
- `.representations { target? }` (a read): what a cut can be on, each its ref, type, name ("Cartoon of Polymer"; a
  measurement named once with its value, "Distance 3.81 Å", never "Distance of Distance") and its type's name as the
  registry gives it (`typeLabel`, "Cartoon": a view lists types by it, never by the id), of the target's structures
  (none: every one). `.get-settings` (a read) answers the settings: a view refreshing after each step never closes a
  gesture, as a commit would.
- `.list` (`CutInfo`: ref, its number, label, shape, flip, position, normal, twist, scale, a cone's angle, its
  representations, drawn, the atoms kept); `.remove`, `.clear`.
- `.settings` and `.show-cut` declare `coalesce`: a slider's drag (a gesture) is one step.
- `.settings { variant?, solidSurface?, fadeNormal?, ghost?, ghostColor?, ghostOpacity?, ghostEdgeOpacity?, ghostResolution? }`
  answers the settings (`ClipSettings`; nothing new: `changed: false`). The variant (pixel: through, pixel by pixel;
  instance: whole copies left out by their center) is one for the scene: the look's component options and every cut
  representation's own clip, which the options leave; a cut written takes it. Why: the engine keeps it per
  representation, so a per-cut choice would change the other cuts on the same representations. The solid surface is the
  look's default (a representation with its own keeps it). The ghost (what the cuts remove as a faint tint and its
  edges) is the canvas look's `clipping.ghost`: its look kept while it is off, with the look's undo and session. The
  arrow's fade (`fadeNormal`, off: the handles' arrow always drawn) is the area's own state (`models.clipping`): a
  checkpoint level and the engine's custom state `struct:clipping`, so Undo and a snapshot keep it.
- `.keep-whole { ref, on, target? }`: the target's atoms are written into the representation's clipping layer with the
  cut's bit (the object's index; the engine has six groups: past them `struct.clipping.cannot-keep`); `.release` clears
  the cut's bit. A removed cut moves the later bits down (`afterRemoval`), so a layer keeps meaning its own cut.
- `.show-cut { ref, on, options? }` draws the cut as the engine's clip volumes shape (translucent walls and solid edges;
  `options`: walls, edges, their colors, the walls' opacity, the edges' width, a plane's and a cone's extent 0.25–4×,
  checked as the shape's params; `CutInfo.drawing`) under its first representation, one drawing a cut (by its tag: drawn
  again, its options change in place); a `clipping.*` run that takes the cut off that representation draws it again
  under the next with its options, in the same step (redrawn outside a step, an undo would leave two). It is a `shape`
  node, never cut.

- **Handles** (`handles.ts`, `handles-geometry.ts`): the active cut's, on the gizmo library
  (`@molstar/graphics/util/gizmo`): its controller draws, hovers, drags, previews, commits and cancels; the clipping
  binding makes a cut a pose (position, rotation, scale; a cone's angle its own gesture on its base rim), previews on
  the live representations outside the state, and commits a release as one `clipping.update` of the cut by its tag with
  only what the drag changed (`dragParams`): one step, one undo back. What a drag is on changing in the state (an undo,
  another edit) cancels it. Each handle says what a drag does (move, slide, plane, rotate, roll, turn, scale, faces);
  the shape's handles at the scene's scale (a box's edges, corners and face knobs; an ellipsoid's sections, tips and
  octant knobs; a cylinder's rims, side and cap knobs; a cone's base rim), the move and turn handles at 90 CSS pixels,
  by shape (a plane: its normal's slide, its two rings; a round cylinder and a cone no ring about their axis). The arrow
  fades toward the viewer only with `fadeNormal`.
- **The draw tool** (`clip-draw`, plugin › Tools › Tool mode): armed by a view's Draw with `{ shape, add }` (what
  `clipping.add` takes besides `drawn`); the view draws the gesture over the canvas and its release runs `clipping.add`
  with `drawn`; its canvas clicks are its own and do nothing; Escape ends it. Its hint names the drag for the shape.
- **The clip tool** (`clip`, plugin › Tools › Tool mode): `tool.set { tool: 'clip', args: { ref } }` makes the cut
  active (`clipping.handles { ref }`, a view: `models.clipping.active`) and shows its handles while it is on; its canvas
  clicks are its own and do nothing, so a drag's click never focuses nor selects; Esc, Done or another tool hides them;
  Escape during a drag cancels the drag only (the tool's `escape`: `clipping.cancel-drag`), a second ends the tool. A
  release that changes nothing (`clipping.update` Unchanged) is not taken: the handles put the cut back; a cone's rim is
  its `angle`. Without a canvas (headless) the tool is on and nothing is drawn; a canvas attached later draws them. A
  cut removed (an undo) takes its handles and the clip tool with it (`tool.clear`); a redo leaves the tool off (a tool
  coming back on its own would claim the canvas unasked). Why a tool: the handles claim the canvas's clicks the way
  every tool does, and the active tool's chip says so. The handles' body (the cut's translucent walls) and a drag's
  ghosts are the controller's: they go with the handles. A view ends the tool when its editor hides (the viewer's
  Clipping section: the handles live with it); the cut stays.

### Superposition

Each method superposes structures onto the reference (the first loaded, or `reference`) with the engine's algorithms
(`alignAndSuperpose`, `tmAlign`, `superposeLigandsByMccs`, the SIFTS mapping, `superpose`) and writes one conformation
transform per structure in one step, tagged with what it was superposed onto, how and the RMSD (the tree is the record:
undo, sessions). The positions are the structures as loaded, so the result is the reference's own transform composed
with it, and the same inputs give the same transform: "already so", `changed: false`. What a structure contributes is
its `targets` entry, else its selection, else its first polymer chain; why it cannot is `struct.superposition.unusable`
(no polymer, not one chain, fewer than `config.superposition.minAtoms`, no mapping, unequal counts). `by-atoms` takes
`atoms`, each structure's targets in the order given (the picks: v5's one-atom history entries, paired in that order,
never merged), else `target` in every structure it selects in; the first of `atoms` leads unless `reference` names one.
`by-database` leaves out the structures with no SIFTS mapping and says so in `warnings`. `superposition.list` is the
structures still where a superposition put them; `.remove` puts one (or every) structure back and drops the record.

### State tree

`plugin.models.stateTree` is the engine's whole node tree as rows in tree order (`StateNode`: ref, parent, depth, kind,
label, description, typeClass, transformer, tags, status, error, hidden, collapsed, ghost, children), read on demand and
cached by the engine's write (`get(ref)` a map read); `failed` counts failed cells. Why one model and not
`models.cells`: the selectors and the page read the same rows. A selector selects over it: a list by `,`; a space (any
ancestor) or `>` (the parent, decorators looked through) chain simple selectors; a simple selector is a kind
(`structure`, `representation`, …, `cell` for plumbing), `*`, `#ref`,
`[label|transformer|ref|kind|tag = *= ^= $= value]` (`=` exact, the others ignoring case) and `:hidden`, `:visible`,
`:failed`, `:decorator`. A malformed one is `struct.state.bad-selector` naming where.

`state.get` reads a node with its params and the actions it offers (or every node); `.update { ref, path?, params }`
writes at the dotted `path` (the value whole there) or merges into the params, coalescing a slider by `ref` + `path`; a
failed cell is never updated (`struct.state.failed-cell`, the cell keeps its values), and an update whose values make
the cell fail is put back. `force: true` retries a failed cell and is no step (`changed: false`: a `changed` run is a
step, and a retry is nothing the person edited; the message says whether it ran or failed again): the cell and what hung
from it are added again with a new version. `.apply`, `.run-action` (by the action's name), `.remove`. A `ref` is a ref
or a selector that matches one node: none is `struct.state.not-found`, several `struct.state.ambiguous` listing them in
`data.matches`. `.set-visibility { selector }` acts on every match as one step. `root` is the tree's root where a node
is applied to. The fields that name nodes say what they take (`Node`: a ref or a selector of one; `Nodes`: a selector;
`Parent`: `root` too), so the command menu's forms and a program read the same rule.

What the state tree page reads besides: `state.applicable { parent }` (the actions and the transformers that apply under
a node or `root`, each `{ id, name, description? }`, by name), `state.read-params { ref, transformer? | action? }` (a
form's `definition` and `values`: the node's own, or what applying or running under it would take, at their defaults),
`state.set-collapsed { ref, collapsed }` (the cell's `cell:collapsed`, saved with the session; `view`, no step: a fold
is not an edit, and a flag write keeps the tree's identity, so the runner's revision does not see it; the conformance
suite's document leaves it out too). **Actions** are v5's (Download Structure, Download Density, Download File, Open
Files, Load Trajectory, Custom Model and Structure Properties, the volume streaming's Init and Boxify, Assign Volume
Colors: `v5-actions.ts`), registered on the engine's state with the lazy part (`parts.ts`: what applies, the forms, the
lookups of `.apply` and `.run-action`), loaded at the first run that needs it; a failed load is not kept. Why: v5's
state tree offered them, and they stay usable there. **Origins**: `.run-action` runs for the person, the host and a
script only (`struct.data.origin-refused`, as `data.run-action`: an action reads around the read policy and
`config.data`); for other origins `.applicable` lists no actions and `.read-params { action }` is refused.
`state.apply`'s reads are judged by its run's origin (the engine's assets). **Params**: `.apply`'s and `.run-action`'s
`params` are checked against the definition (`invalid`, `struct.state.bad-params`: an unknown key, a wrong type) and
normalized over its defaults.

## Interaction

One hover target for every surface (`src/models/hover.ts`, the `hover` feature: `plugin.models.hover`,
`plugin.models.highlight`, the label registry, the `hover.*` and `highlight.*` commands, all `transient`, `safe`, never
a step). The canvas's hover reaches it through the pointer input (plugin › Events › Pointer); a surface without a canvas
pointer (a scene row, the sequence band, a plot's crosshair) or a host sets it with
`hover.set { target | null, surface? }` (`surface` default `command`); `hover.clear { surface? }` leaves one or all.
Headless the pipeline is the same below the pick, so it is tested in Node. The minimal spec has no `hover` feature: no
hover model, no hover events. Why: every surface reads one state; a surface never lights another directly.

- **Per surface and view, written in place**: `on(surface, viewId?)` is that surface's state, `current` the last
  surface's (none once it leaves). A hover is one object per surface, its `target`, `lines` and `label` made when read
  and kept until the next change; the state is told on each change with the same object. A canvas move is compared with
  the current one at the hover level by indices (structure, unit or model, residue or atom index), so a move within the
  residue changes nothing. A bond is keyed by its first bond's two atoms and, once it changed, taken as its atoms (v5's
  conversion; a click's too). A pick's target is exact atoms (`bundle`, `structureHash`) of its structure's scene ref.
- **Other picks**: a pick that is not atoms (a volume, an isosurface, a cell, a shape, a particle, any other kind) is
  the hover's `engineLoci`, as the engine gave it (compared by the engine's equality): no target; lit on the canvas as
  it is; labelled in the engine's words for any loci (v5's label manager's default, `lociLabel`), its parts a line each
  (every non-atom label is its maker's markup, v5's HTML: its breaks are parts, its tags dropped, plain text after), a
  volume's value at the point under the pointer beside them (in the picked instance's frame; a move over the same loci
  is a new hover for a volume, its value moved, and nothing for any other kind). A click on one runs no binding (v5's:
  nothing, or its link), never a click on nothing. Why: the author's "no hover label on volumes".
- **Order**: the state first, then `current`, then the `hover` channel, then the event (plugin › Events).
- **One set of lines a hover**: the event and the state share the slot's lines while it holds that hover, so a provider
  runs once a hover, however many read it (the budget counts hovers, not reads).
- **The scene's structures**: after each engine update, a hover of a structure no longer in the scene leaves (a pick by
  its structure, a given target by its refs), and so do the channels' and marks' targets naming a ref no longer there;
  the pointer input forgets its last click (no double click across a removal). Why: nothing lights or labels atoms that
  are gone; an undo that removes a structure clears what named it.
- **One hover sink**: the feature registers with the pointer input (`ctx.input.registerHover(sink, owner)`: its hover
  and a target's label; a registration's `dispose` removes only its own); a second is refused, said
  (`struct.pointer.hover-taken`).
- **Particles** (`HoverState.particle`, a provider's `particleLine`): not built (the particle lists' lane).

### Pick

`scene.pick { point | ray, granularity?, view? }` (the scene feature's lazy command, its code `pick.ts`; a `read`, safe,
unrecorded; the label the hover's registry's when composed, else empty): what is under a point (CSS px from the view's
top-left) or along a ray, read through the attached canvas's pick pass (`asyncIdentify`, every backend), as exact atoms
at the level (`config.interaction.granularity.hover` by default), its label as text and where it hit; `null` for empty
space, a shape or a volume, for what a hidden representation still holds in the pick buffer, and for atoms its
transparency layers make fully transparent (a hide; the last layer over them wins). Exactly one of `point` and `ray`
(`invalid`); no view `blocked` (`struct.view.none`); another view `struct.view.not-found`. Why a command: a view's own
pick (the measure tool's, a plot's) and a host's ask the same pass the pointer does, headless in a test.

### Channels

`plugin.models.highlight`: `channels` (a map by channel; `hover` read live from the hover model, the others set by
`highlight.set { channel, target }`, cleared by `highlight.clear { channel? }`) and `marks` (by owner:
`highlight.mark { owner, target, tone?, dim?, name? }` (`name`: what the owner calls the range, "Aligned range"), one
mark per tone, a new one of a tone replacing it; `highlight.unmark { owner, target? }`). A channel is written only when
its target changes (`changed: false` otherwise). 2D surfaces light rows from both, each channel's color the theme's.
**Marks are their own channel in 3D**, drawn always while their owner has them, under the one highlight: each tone a
marker bit of its own (the engine's bits 8 primary and 4 secondary, `MarkerAction.MarkPrimary`, `MarkSecondary`;
`LociHighlightManager.markTone`, cleared by `clearMarkTones` and `Clear`), so a hover (bit 1) comes and goes over them
and a selection (bit 2) is drawn as today; precedence hover > select > primary > secondary, and where both tones share a
residue the primary wins (one color a residue, as the plot's outline is the primary's). Why: the author kept the box's
ranges visible while pointing at the plot or a residue ("Yes, keep them"). The tones are one source, the look's (Canvas
› Look and device: `marking.markPrimaryColor` and `markSecondaryColor`, beside the highlight and select colors, in the
same settings form, saved with the look and undone with it; the engine's defaults `#c026d3` fuchsia and `#8d6e63` brown
(the app's secondary `#e5001a`: the brown read olive over pLDDT's bands), a host's through `config.canvas.lookDefaults`;
a look saved before them reads the defaults, `markTonesOf`; why the look: the author asked for the colors to be
configurable as the highlight's are; defaults: apart from what they are drawn over and beside, pLDDT's four bands, the
highlight's pink, the select's green and the PAE heat map's greens, by at least 47 ΔE76, each 3.5:1 or more against both
themes' backgrounds; why: a yellow and an orange read as pLDDT's low and very low bands on an AlphaFold model; in 3D a
tone is mixed in at the highlight's strength, 0.3, so over pLDDT's blues the secondary reads a muted grey-green, the
primary a violet): the canvas feature writes them to the renderer (`markPrimaryColor`, `markSecondaryColor`, look props)
with the rest of the look; the PAE plot (its outline, diagonal segments, bars and swatches) and the band (its marks'
channels, Sequence › Link) read `CanvasModel.markTones(view?)`, told only when a tone changes, so they follow a look
change. **In 3D one highlight**: the channel of the highest priority (`config.interaction.channels.<name>.priority`:
hover 50, link 45, preview 40, measurement 35, search 30) draws it, written to the engine's highlight manager (drawn on
the attached canvas through the bridge's mark provider, plugin › Engine bridge; on a view attached again every highlight
on the canvas is cleared and what wins written, as a hover cleared while detached reached no canvas) once a microtask
(however many changes came; a settle source while pending) and only when what wins changed: its kind, name and version,
or the scene (an engine update redraws, an undo and a redo too); the marks likewise when they or the scene changed. The
comparison reads numbers and names; a hover's pick goes to the engine as it gave it, with the hover level as the
highlight's granularity (the engine makes the level's atoms). Selection is not a channel (plugin › Selection).

### Granularity

The level a pick is made a target at, per gesture: `config.interaction.granularity.hover`, `select` (the selection
model's level when composed, its toolbar's), `focus`, `measure` (residue, residue, residue, element). **The picking
level is one** (v5's): the hover and the canvas's clicks take the selection model's level when composed (the toolbar's
menu, `selection.set-granularity`), and so does the context menu's pick (`scene.pick` without a `granularity`);
`granularity.hover` is the hover's (and the menu's) level without a Selection feature. Decided over a host switch
(`levelSets`): one level, as v5's; a host wanting another hover level composes no Selection or passes `granularity`.
Why: a chosen Chain that highlights a residue tells the person a click selects a residue. **All instances**
(`element-instances`, `residue-instances`, `chain-instances`: v5's) are the level in every instance (symmetry operator)
of the structure, the engine's instance levels. Secondary structure is a residue until the engine has the level. A
coarse level the hover compares by its unit or model (a move inside it can count as a new target: a label more, never a
wrong one).

- **A pick is of the scene's structure**: the canvas picks what a representation draws, a component's substructure (or
  the structure under its conformation transform); its target names the topmost structure cell (the engine's
  substructure-parent map) and its atoms are remapped onto that structure before the level is applied, as the engine
  normalizes (`onScene`); the hover's atoms and its label's too, so a structure or model level counts the whole
  structure. Why: a target of the component's own structure resolves to nothing in the scene (the click's `not-found`).

### Labels

One registry (`src/models/hover-labels.ts`): each composed part's `StructFeature.labels` in the composed order, highest
`priority` first (`config.interaction.labels.priority` by id over a provider's own), the engine's label manager as one
provider below them (`engine.labels`, `text`: the engine puts names in its markup unescaped, so its own tags are dropped
and the rest shown as written) until its providers are ported. The core's (`src/features/hover/labels.ts`):
`core.element` (an atom: its name, alt id, element), `core.residue` (its name and number in `config.targets.numbering`,
the other numbering beside it, named ("MET 23 label 1"), when they differ: EC-327; several in the selection's words, "A
23–34 · 12 residues"), `core.chain` (the chain in the numbering, the entity's description), `core.structure` (entry,
model, operator; muted).

- **A line says its format**: `text` (default), `html` (inline markup for `@molstar/ui`'s safe inline parser: its tags
  only, the data escaped with `escapeHtml`), `markdown`. A format left out of `config.interaction.labels.formats` is
  shown as its text (`lineText`: tags dropped, references decoded). `label` is the lines as text, one a line.
- **A group's lines merge** into one ("Validation: clash; outlier"), at the first's place, a warning when one is.
- **Bounded**: lines are made for the hovered target only, when read; a provider past
  `config.interaction.labels.budgetMs` (2, timed on the clock port's `now`: a test's `manualClock({ now: 'frame' })`
  times nothing) is skipped for that hover, three in a row and it is off for the session (`struct.label.slow`, once);
  one that throws is left out (`struct.label.threw`, once). A provider marked `core` is read at once; a view reads the
  others after `config.interaction.labels.delayMs.extensions` (120 ms) of rest and cuts as it lays out. The core's take
  under 0.1 ms for a residue (heavy lane, `features/hover/_test/hover.test.ts`).
- **Shared with Seq\***: a residue's lines come from this registry (the structure link asks it), so the card and the 3D
  label never disagree.

## Events

`plugin.events` (`src/events/`): what happened, beside the models' states (what is). A stream per kind of
`StructEventTable` (`command`, `history`, `hover`, `click`, `drag`, `key`, `issue`, `log`, `frame`, `canvas`, and what
the areas add with `declare module`, `loaded` among them), and `ext[id][name]` for an extension's (`ext.<id>.<name>`).
Each is `@molstar/core/reactive`'s `Observable`: `subscribe` and `pipe`, never `next`. `plugin.on(kind, fn, filter?)` is
a `filter` and a listener in one call (`surface`, `button`, `modifiers`; a field the event lacks never passes),
returning the unlisten. Why: a host observes the same occurrences the behaviors hear, typed, and changes nothing by
listening.

- **Opened with the first subscriber**, closed with the last: with none the registry hears nobody and no event object is
  made (`wants`). Delivery is the registry's (plugin › Behaviors › Events): synchronous, the behaviors first.
- **A subscriber that throws** is the plugin's log (`struct.behavior.listener-threw`), never the process-wide handler;
  the others still hear.
- **`dispose`** completes every stream; a subscribe after it completes at once.
- **Sources**: `log` and `issue` from the log (each entry written, each issue reported); `canvas` from the views
  (attached, detached) and from the engine's own subjects through the bridge (`resized`: `Canvas3D.resized`;
  `context-lost`, `context-restored`: the canvas context's); `frame` after the canvas drew, only while observed; the
  pointer kinds from the pointer input. `session` and `snapshot` are not emitted yet (their areas' followups).

### Bindings

`core.behavior.pointer-bindings` (the core's, on): every gesture on every surface reaches it before its event; its
params are one table, `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` for nothing. Gestures:
`click`, `dblclick`, `click-empty` and `dblclick-empty` (on nothing: never the command of a click on something, run
without its target), `click-link` (a click on a visual that links: its props' `snapshotKey` or `markdownCommands`, a
MolViewSpec label: tried first, so focus does not also take it; a plain `click` when nothing takes it: the Select mode,
a modifier, its behavior off), `drag`; modifiers `+alt`, `+mod` (Cmd or Ctrl), `+shift`, written in that order (a key is
made canonical: `ctrl`, `cmd`, `meta` read as `mod`); the mode is the selection's (`models.selection.mode`,
`config.interaction.clickMode` at start; `interact` without a selection). A gesture's binding is the first of: the
surface's with the mode, the surface's, `*`'s with the mode, `*`'s. The command runs with the gesture's target
(`{ target }`; `highlight.mark` with the surface as `owner`; a click on nothing with none); a pick of a volume, a shape
or a list with its node's part (`{ part }`, Selection › A selection of any kind), and only a selection op runs on it
(another binding runs nothing: a part is no click on nothing). The default is the interaction matrix:

| Key                             | Command            |
| ------------------------------- | ------------------ |
| `canvas.click@interact`         | `focus.set`        |
| `canvas.click@select`           | `selection.toggle` |
| `canvas.click-empty@interact`   | `camera.reset`     |
| `canvas.click-empty@select`     | `selection.clear`  |
| `canvas.click-empty+mod@select` | `camera.reset`     |
| `canvas.dblclick`               | `focus.set`        |
| `canvas.dblclick-empty`         | `camera.reset`     |
| `*.click+mod`                   | `selection.toggle` |
| `*.click+shift`                 | `selection.extend` |
| `sequence.click`                | `selection.toggle` |
| `sequence.dblclick`             | `focus.set`        |
| `scene.dblclick`                | `focus.set`        |
| `pae.click`                     | `selection.set`    |
| `pae.drag`                      | `highlight.mark`   |

- **Select mode's click is v5's** (its select behavior's toggle): a click adds what it picks, a click on what is all
  selected removes it, Shift toggles the range from the last pick; a double click's two clicks toggle in and out, so it
  focuses and leaves the selection as it was. Why: picking several parts one by one is what Select mode is for (the
  author, 2026-11-27); a replace made each click undo the one before. Selection stays view state: no undo step a click.
- **The band's click is the canvas's** (`sequence.click`, in both modes: a click there is always a selection's; at the
  selection's level; its double click `sequence.dblclick`, counted as the canvas's): it adds, a click on what is all
  selected removes it in one click, Shift extends, Cmd/Ctrl toggles, through this table and the selection's ops, never a
  path of the band's own (Sequence › Link: Seq\*'s clicks are the plugin's to decide). Why: the author, 2026-12-01: the
  sequence selection "additive by default", as on the structure, and one click to deselect.
- **A click on nothing is v5's** (its focus behavior's reset on empty): Interact resets the camera, Select clears the
  selection (Cmd/Ctrl resets the camera there), a double click resets the camera in both modes. Why: a click on empty
  canvas never runs a command that needs a target (it said "'selection' selects nothing").
- **A tool on takes the canvas** (plugin › Tools › Tool mode): the table yields every canvas gesture to it, the other
  surfaces keep theirs.
- **A binding to a command the composition lacks runs nothing** (kept as `null`: a less specific key never takes the
  gesture). A default one is skipped silently (the minimal spec's); a host's or a person's is said in one info issue,
  again when the set changes (`struct.binding.missing-command`, EC-390).
- **A host changes what a gesture does** by `plugin.behaviors.update('core.behavior.pointer-bindings', { table })`
  (merged by entry), a patch in `overrides`, switching it off, or a behavior of its own under the id; then listens to
  `click`. Events are observe-only.
- **The engine's own click behaviors** (select, focus and highlight on click) are not composed: a click acts once,
  through the bindings.

### Pointer

The pointer input (`src/events/input.ts`): the canvas's hover, click, drag and key through the bridge (`followInput`,
the engine's interaction behaviors, their replayed values skipped), and a surface's gestures forwarded by the viewer
(`input.gesture`, `input.keyInput`). Payloads carry the plugin's `Target` (JSON-safe, what commands take); `loci()`
makes the engine's atoms on request; a pointer event's `label` is made when read.

- **A right click is the canvas menu's** (the viewer's): it runs no binding and goes out as no click. Why: a right click
  on nothing reset the camera and then opened the menu.
- **A host takes the canvas's clicks** (`StructExtensionContext.canvasClicks.take(take)`, `input.takeCanvasClicks`):
  while `take()` says so, a canvas click runs no binding and goes out as no event. Why: an overlay a press outside
  closes (the viewer's command menu) closes on that click without it also focusing or resetting the camera; a drag is no
  click, so the camera still turns.

- **A click**: the bindings first (the command started), then `click` with `command` (the first a behavior started) and
  `count`. A surface that forwards where a press went `down` is judged by the engine's rule (`isClickMove`, core's
  `util/input/click-slop`) with `config.interaction.clickSlopPx` (4 px; 10 on touch): a mouse or pen moved under it, a
  touch at most it, a touch measured by its `path` when given (else the straight line). The canvas never forwards
  `down`: its clicks are the engine's input observer's, the same rule, whose slop the bridge sets from `clickSlopPx` on
  attach (`followCanvas`; XR keeps the engine's 20). Why: one value and one rule for what a click is, wherever the press
  was.
- **A double click**: a second click on the same target (by pick at the select level, else by value) within
  `config.events.doubleClickMs` (300), or a surface's `count: 2`; never on the canvas while a tool is on (each click its
  pick). `config.events.doubleClick`: `immediate` (each click runs at once, then the double's binding; the event's
  `command` the first of them) or `wait` (a click waits on the clock port's frames and runs only if no second follows;
  the second runs the double's only). A waiting click is a settle source: `settle()` waits for it, stepping a manual
  clock. A surface's own second (`count: 2`) starts no third. On nothing the second click runs only the double's
  binding, and not the command its first click ran (`GestureInput.ran`): Interact one reset; Select one clear, then one
  reset. Why: a reset or a clear run twice is a stutter.
- **A drag** the canvas did not claim: the bindings' `drag`, then `drag` (`phase`).
- **A key** (`mod+z` form, its scope): the nearest key behavior takes it (plugin › Behaviors); else `key`.
- **Hover** goes to the one registered hover sink: the hover feature's, when composed (plugin › Interaction).

## Canvas

### Look and device

- **Every Canvas3D prop is the look or the device** (`CanvasPropSides`, `features/canvas/look.ts`; a group holding both
  by its items): the look changes the picture another person sees, the device what this machine does. The table test
  lists every engine prop: a new one fails until classified. Why: a session opened elsewhere looks the same (the look
  travels) and runs as well as that machine allows (the device stays).
- **The look** (`plugin.models.canvas.look(view)`, `StructView.canvas`) is by section, each item the engine's param of
  the same meaning: background (color, transparent, style), lighting (lights, ambient, exposure, colour space),
  occlusion, shadow, outline, depth of field, bloom, glow light, tone mapping (each `{ on, params }`, the params kept
  while off), the effects' order (`effectOrder`, the canvas's `postprocessing.priority` by effect id: lower runs earlier
  where the effects' groups and constraints leave it open; a patch replaces it whole and the canvas draws it whole, an
  effect it does not name at its own order; `canvas.set` refuses anything but a map of numbers, and with a canvas
  attached an id it does not list, `struct.canvas.unknown-item`; a look saved before it is read over the defaults' empty
  map, today's order), fog, illumination (its look; its iteration budget is the device's), marking (the 3D marks' colors
  and strengths, dimming, edges), camera (projection, field of view in degrees; stereo is the device's: the viewer's
  hardware), clipping (radius, near, far, minimum near, the scene's radius factor, the clip ghost; `near` off keeps the
  near plane at the scene's radius, the engine's `cameraClipping.near`, as `far` does the far plane).
- **The model follows the engine's own writes** of the view's props (`settingsUpdated`, the bridge's `settings` canvas
  event: a snapshot step's canvas, the MolViewSpec runtime's reset): their look items become the model's look (a
  background equal to the shown one is the model's own draw; another is the engine's, taken, and the shown one drawn
  over it again), so the model stays the one owner of what is drawn again, saved and undone. Why: a write the model
  missed is undone by its next draw (a MolViewSpec's white background drawn black). Two items read from the canvas are
  not taken: an effect this device cannot draw (`drawn.unsupported`: the engine turns it off, whatever the write asked)
  keeps the look's value, `drawn` read in the same step (the engine tells a new backend and its settings at once; the
  view code loaded, it is read synchronously), and the effects' order stays the look's (a person's or a session's, drawn
  again over the write's: a reset writes each effect's own order, a change no one made). An effect the canvas does not
  list needs nothing: the canvas keeps its value aside and reads it back as given (`EffectList.apply`).
- **What the canvas draws** (`models.canvas.drawn`, `CanvasDrawn`; none while no view is attached): the effects the main
  view's canvas lists and the optional passes its context composes (the canvas's own, `Canvas3D.effects` and the
  context's pass registry: the engine's lists stay empty for a canvas attached to it), why the device cannot draw a
  feature (`getUnsupportedReasons`, by effect id or pass kind), the order param of the output chain's effects it lists
  (the engine's, `getPostprocessingParams(...).priority`) and the display range in effect for the one the device asks
  (`describeDisplayRange`). Made in the lazy view code (`drawnOf`, `view-props.ts`) at attach, again as the canvas's
  list, its passes, its context (the screen's range), every screen change (`(dynamic-range: high)`: the context tells
  one only while its range is automatic, a forced one says what this screen shows), the backend (a restore) or the
  device's settings change. Why: a view's settings show what the canvas draws, never reaching the engine; the canvas's
  composition is its host's (the page's and the headless hosts compose the built-in effects and passes).
- **`canvas.set { view, look }`** is a commit (one undo step; a slider's gesture one step, `coalesce`), a patch by
  section and item, colors as numbers or `#rrggbb`; an unknown section or item is refused (`struct.canvas.unknown-item`,
  the allowed names in `data`); "already so" changes nothing. The look is a checkpoint level (`canvas`): undo restores
  it. A second view starts with a copy of the first's.
- **The session keeps the look per view, never the device**: the `scene` level's `look` nodes (`params.props`: the look
  by section). The canvas feature gives them (`provideLooks`, `session/looks.ts`, apart from the session's lazy code);
  an engine props object (a v5 session's) is read as its look items, the device's dropped. A snapshot step keeps the
  look as the engine's custom state (`struct:canvas-look`), never Canvas3D's props or its context; showing a step
  restores its look through the model. Without the canvas feature nothing of the canvas is saved.
- **The shown mark** (`models.canvas.shownMark`, the selection's reaction's, plugin › Selection › Marks): the selection
  color, edge and strength drawn over the look's, never saved, no undo step, never read back into the look. While one is
  shown, an engine-side write of the view's props keeps the look's `marking` as it was (the engine's own `marking`
  change is replaced, as the shown mark's draw cannot be told from it); with none shown it is adopted as any look item.
- **The shown background** (`canvas.set-shown-background { color | null }`, a view effect): drawn over the look's, never
  saved, no undo step; `null` draws the look's. `look.behavior.background-follows-ui` (off; a host's option) shows
  `light` (white) or `dark` (black) by `models.settings.uiTheme`, unless a person set the background
  (`models.canvas.backgroundSet`: a `canvas.set` of a person's origin with a background color, any color: the origin as
  the runner reads it, `runOrigin`, so a run with none is a person's, as a look row's transaction is; a look restored by
  undo, redo or a session says it by its color, the defaults' unset): the look's shows; switched off, the look's shows
  again. An image asks for the look's background, but the engine's image pass draws with the canvas's renderer: the
  picture is of the background shown. Why: what the person sees is what they export, and the look's would need the
  engine's pass to honour `renderer.backgroundColor`.
- **Background styles** (`models.canvas.backgroundStyles`, `addBackgroundStyles` from an extension's `init`, undone with
  it): named values of the look's `background.style` (v5's `PluginConfig.Background.Styles`: an image, a skybox), drawn
  by the canvas settings as the style's Presets; a pick is an ordinary `canvas.set`. An id offered twice is refused. Why
  a registry on the model: the look's params stay the engine's, the styles are data an extension adds; their files are
  read by the engine only when drawn.
- **The device** is the settings model's `device` area (the canvas feature's `settings`, `StructFeature.settingsArea`):
  `settings.set { area: 'device' }`, a preference, never undone, never in a session. Applied to each view as it attaches
  and on each change: pixel scale, resolution mode, pick scale, transparency and the display range (the canvas context),
  multi-sampling (v5's group: mode, level, flicker, occlusion reuse), sharpening (its params), hierarchical-Z culling
  (its group), illumination's budget and pace (renders per frame, target frame rate), the trackball's spin or rock
  (`animate`, `camera.spin`: the toolbar's Spin), the camera helper (axes, scale bar), the controls' speeds, stereo;
  reduced motion makes camera moves cuts. The rest of v5's Viewport, each the engine's param with its default:
  postprocessing on and its antialiasing, the checkered transparent background, depth peeling's passes, the volumes'
  resolution, pick padding and alpha threshold, the interaction release time, the engine's own camera reset (duration,
  easing, trajectory: a reset Canvas3D asks for without a duration; the plugin's moves ease by
  `config.camera.transition`, Camera), manual reset, the trackball's other params, stereo's eyes (`stereoCamera`, while
  `stereo` is on), the interaction helper, the renderer's device items (`rendering`), the viewport, the XR pointer and
  XR's scene (`xrView`). Every engine prop of the device side has a device setting that reaches it, every look prop is
  read into the look and written back (`features/canvas/_test/device.test.ts`, a sweep: a new engine prop fails until
  routed). The backend, power preference, XR, frame-rate cap and drawing while hidden are kept for the viewer to apply
  (it makes the canvas and runs the loop). One default is the device's own: the checkered transparent background is on
  (the engine's is off), so a transparent look shows as checkers on the canvas (its element's style) while an image
  exported keeps the transparency, no checkers in it; the person may turn them off on this device. Why: the page paints
  the stage's color behind a transparent canvas, so without them transparency looked like the stage's color. Why not
  forced on while transparent: the setting would then do nothing.
- **The look as params** (`features/canvas/look-params.ts`, imported by a view only): each section of the look as the
  engine's params of the same meaning (`canvasLookParams`), a section's values from the look (`canvasLookValues`) and
  the `canvas.set` patch of edited values (`canvasLookPatch`); illumination's section is one param, the engine's group
  of its look items switched by its `enabled` (a form draws it as one switch row), the look's value and its patch as
  before. Why: the canvas settings card draws every item with the one form, so a new engine param is a row there, not a
  control.
- **The model writes the view**: the look over what the canvas has (so the device's props stay), on attach and on each
  change. What writes Canvas3D (`features/canvas/view-props.ts`) loads with the first view; `settle` waits for it
  (`lazy`). Why: a plugin with no view never loads it (the bundle budget).

### Camera

- **`plugin.models.camera`**: `view(id)` (`StructView.camera`, `CameraState`: position, target, up, field of view in
  degrees, projection, near, far, radius) and `history(id)`, per view. Commands write the engine's camera through its
  camera manager and the model follows; during gestures and Canvas3D's own transitions the model mirrors the camera on
  each drawn frame (the engine has no hook to route a gesture through a model), compared in place with the engine
  camera's state and written only when it moved: a still frame (TAA, illumination) allocates nothing in the plugin (the
  bridge's events are made once). The guard: `npx vitest run -c packages/struct/plugin/vitest.perf.config.ts`.
- **Every move a command makes** (`frame`, `reset`, `orient`, `reset-axes`, `back`, `set`) passes
  `config.camera.transition.easing` (`cubic-in-out`) with `config.camera.transition.durationMs` (250; a command's
  `durationMs` wins); never the engine's own default (linear). Under the device's reduced motion a move is a cut. A
  transition runs from the first frame after it was set (the engine's `CameraTransitionManager`), not from the last
  frame drawn: the loop ticks only while the canvas has work (plugin › Ports, the clock), so the last frame may be
  seconds old and a start there would cut.
- **History**: every finished move keeps the camera it left, `config.camera.historySize` (20) deep, per view;
  `camera.back` returns to the newest and takes it off. Moving the camera is never an undo step. Canvas3D resolves a
  move at its next frame's commit (where the scene's bounds are known), so a move the command cannot see settled is
  remembered at that commit, if it moved the camera, and reports `changed` (its "already there" is known only then; a
  canvas idle after the request applied it at once); two moves before a frame keep the first one's camera, per view; a
  move waiting on a canvas that ends or is replaced is dropped, so the next view's moves are remembered. A reset says
  "already there" before the commit where the visible scene's focus is the camera now, and goes nowhere with nothing
  visible (Canvas3D's reset does neither); nothing is remembered for either.
- **A camera is checked** (`camera.set`'s `check`): position, target and up three finite numbers, fov, near, far and
  radius finite, the projection perspective or orthographic; else `invalid` before the engine sees it. Why: its camera
  may come from a file, a link or a session (untrusted), and NaN in the engine's camera blanks the view.
- **Headless**: the model exists with no view (a pending camera): `camera.set` writes it, `camera.snapshot` reads it,
  the view attached next applies it. `camera.frame` frames it as the engine's focus would (the target's spheres, else
  every top-level structure's; `config.camera.headlessSize`, `framePadding`; `features/camera/headless.ts`), so
  `frame-on-load` frames a headless load and what reads the camera (streaming around it) sees the structure, not the
  origin. The other moves (`reset`, `orient`, `reset-axes`, `back`) need a view (`struct.view.none`).
- **Framing (v5's)**: `camera.frame` frames a target at v5's focus (its sphere's `r` + 4 Å, at least 1: the engine's
  `extraRadius` and `minRadius`) and the whole scene as v5's reset (`r`), with a view and headless alike
  (`framedRadius`, `features/camera/headless.ts`). `config.camera.framePadding` (0) adds `r × padding` on top of either:
  a target's given to the engine's focus in `extraRadius`, the scene's by a snapshot provider the canvas resolves at its
  reset. `camera.reset` stays the engine's. Why: v5 fidelity, a small target (an atom, a ligand) framed as v5 frames it;
  a padding as a fraction alone framed an atom at 0.01 Å.
- **Saved views** (the camera feature's: the model and the `camera-views` level in `index.ts`, `model.ts`; the command a
  lazy one, its code `saved-views.ts`): `camera.save-view { name, view? }` (a `commit`, one step labelled by the name)
  keeps the view's camera (the drawn one, else the pending one) under a trimmed name in `plugin.models.savedViews`, in
  the order first saved; the same name replaces its camera (the same camera: `changed: false`); no name is `invalid`.
  The list is the `camera-views` checkpoint level: undone and redone. A view restores one with `camera.set { camera }`
  (no second restore command). Saved and opened as the session's `camera-views` level (with `camera`; plugin › Session,
  Levels). Why the document: a saved view is authored, as a snapshot's camera is, unlike the camera's position (the
  view's: saved, never undone).

### Image

- **One path for every picture** (`export.image`, `StructView.image(request)`): a screenshot, the export card's preview,
  a video frame (`format: 'rgba'`), a headless render. `StructView.image` runs `export.image` for its view (a request's
  `signal` is the run's) and rejects with the run's code. With no view the run is `blocked` (`struct.view.none`,
  `when`).
- **Resolve** (`resolvePlan`, synchronous: the command's `check`, its dry run and `models.export.resolve`): the size
  (`viewport`: the view's, else `config.camera.headlessSize`; a name of `config.export.image.sizes`; custom pixels; a
  print size in mm or in at a DPI, default `config.export.image.dpi`), `config.export.image.maxPixels` the one bound
  (`struct.export.too-large`, a print size with the largest DPI that fits), at least `config.export.crop.minPx` a side
  (`struct.export.bad-size`), a crop box inside the frame (`struct.export.bad-crop`). All `invalid`, before any render.
  A run resolves again when it starts (the look or the view may have changed while it waited).
- **Tiles**: past the device's render target (its smaller of renderbuffer and texture size;
  `config.export.tile.maxTargetPx` caps it, 0: the device's), the engine's image pass renders the frame as tiles
  (`ImagePass.getPixels`: sub-frusta of the one camera by `Camera.Crop`, each rendering an overlap past its part,
  stitched; a gradient or image background spans the frame). The overlap is the effects' screen reach at the view's
  camera (the engine's `chainReach`: each effect states its own, `reach(value, view)` in frame pixels; the scene's
  passes side by side, the largest counts, the output chain's added), at least `config.export.tile.overlapPx` (64), at
  most three eighths of the target. Bloom in emissive mode counts at render only (it draws with something emissive). An
  effect that reaches past an eighth of the target (raised to what the tiles overlap anyway: the engine's
  `ImageTiles.tileBudget`) reads the frame's context past a tile where it can (occlusion's samples, the shadows' and
  illumination's rays: the whole frame rendered once at a power-of-two fraction, its depths and with illumination its
  tracing input, counted in the memory estimate); bloom past three eighths, its coarser levels gathered from the tiles.
  One that cannot (depth of field at its widest on a small target) keeps its reach up to three eighths, past it it is
  turned off for that render with one warning (`struct.export.effects-off`). The grid is known when the frame resolves.
  `config.export.image.guardBand: 'auto'` renders past the frame's edges as far as the effects reach (the engine's
  `ImageParams.guardBand`, at most an eighth of the longer side), so that its edges are shaded by what lies outside the
  view: the frame one tile only where it fits with its band, the band counted in the estimate. A request's `guardBand`
  overrides the config's (the image panel's Guard band, sent where it differs).
- **Render** with the export's own image pass (one per canvas, kept; its targets released after each render): the
  canvas's props (the image as the canvas draws it), the look's background asked for (the pass draws the canvas's: the
  shown one, `drawnBackground`), the request's transparency and overlays (axes, scale drawn into the pixels; the Legend,
  the themes in use as the canvas corner has them, `lookMenu.legends`, drawn over the top-right corner after a crop and
  into every frame of a video, the top-left mirrored when the document reads right to left: `legend-overlay.ts`, its
  swatches and a gradient's ramp (its first and last labels at its ends) into the RGBA, its words through a 2D canvas
  where the platform has one), illumination at `config.illumination.exportIterations`, or, a person's choice on the
  request, v5's `illumination: { extraIterations }` (the canvas's iterations doubled that many times; an image traces at
  the quality its iteration sets, never adapted to the frame time, the same however it tiles). The canvas, its props,
  the scene and the camera are untouched; the export is never a step (`output`).
- **Crop, then encode**: a box (clamped to the frame) reads only its part of the frame (tiles outside it are not
  rendered); `auto` is the render's content box (pixels not the background drawn, the canvas's renderer's as v5's
  `canvasProps.renderer.backgroundColor`, or not transparent: a light theme's white read as content made the whole
  frame) with a margin of `config.export.crop.autoMargin` (5 %) of its size on each side, kept inside the frame
  (`withMargin`), at least `minPx` a side. Why the margin: the content box touched the drawing's edge (a ribbon cut at
  the picture's border). **Expand**: a crop's `expand` (`{ x, y, width, height, expand }`, `{ auto: true, expand }`)
  adds that many frame pixels on each side of the drawn box or of Auto-crop's (after its margin), kept inside the frame
  (`expandRegion`, `drawnRegion`; default 0; under 0 or not a number `struct.export.bad-crop`, "Expand is a number of
  pixels, 0 or more", `data: { expand }`: the crop's code, its own words). Why pixels, not a share of the box: the same
  margin on every side whatever the box's shape, and the number reads as what the file gains. PNG by core's deflate (the
  same bytes in the browser and in Node), raw RGBA; JPEG and WebP by the platform's encoder (`OffscreenCanvas`), else
  `struct.export.format-unsupported`. JPEG HDR (`jpeg-hdr`, v5's): the frame rendered again in the extended range
  (`ImagePass.getHdrImagePixels`, tiled as the standard one, cropped with it, the legend's pixels its standard ones),
  its gain map against the standard image up to `headroom` (default 4, two stops), both encoded as JPEG and written as
  one gain-map JPEG (`@molstar/io`'s `writeGainMapJpeg`); a plain JPEG and `struct.export.no-hdr` where nothing is
  brighter than white or the device has no half-float images. Why: an HDR screen shows the emitters, bloom and glow
  light brighter than white, as the canvas does.
- **Memory**: the plan's `bytes` is the peak (`peakBytes`): the frame as RGBA, a tile's read-back when tiled, an auto
  crop's copy, for PNG the filtered rows and the deflate's buffer (about 3.1 frames); for JPEG HDR the frame again as
  floats (with its tile and crop), the gain map and its gains. Streaming the crop and the rows is a TODO.
- **The frame renderer** (`models.export.frames(request)`, `render.ts`'s `frameRenderer`): for a run that holds the
  export lane (a video), which cannot run `export.image` per frame (it would wait behind itself) and should not resolve
  and prepare per frame. The request resolved once (refused with the plan's code, `struct.view.none` with no view), the
  pass's props set once (what cannot tile turned off with the one warning), the background prepared once; then
  `frame(signal?)` sets the props again (the pass is shared: a preview may run between frames) and reads the scene as it
  is now as raw RGBA, the overlays drawn in, aborted between tiles. The frames' part (`frameRegion`): a drawn crop's box
  every frame, else the whole frame (an Auto-crop's box would jump: a video's Auto-crop is its run's, the box every
  frame fits given as a drawn crop, from `turnBox`, `drawnBox` and `autoRegion`), its sides made multiples of the
  request's `align` (an encoder's even sides, EC-394): a crop's outward, a pixel more of the frame at its end (at its
  start where the end is the frame's), the region encoded never cut (the preview outlines it); the whole frame's inward
  (its edge: `rounded`, said). An image's crop is as drawn (no `align`). A `draft` request (a video's Auto-crop samples:
  read for what they draw, not their light) renders without multi-sampling and with the path tracer off.
  `models.export.region`: the region another output (an extension's: hence a public writer, `setRegion`) encodes,
  fractions of the frame, none where it is the whole frame. The rule: only the picked output's view writes it, for the
  current request (its plan's region, then its run's; cleared at once when the request changes, never an earlier run's
  or a kept file's); it is cleared when the output picked changes (the image model, before the new one writes), when
  that view goes (the panel closed, the output dropped) and when its plan is refused or its run fails or is cancelled;
  readers (the viewer's preview, which outlines it) take it as the last plan's or run's region, never as live. The code
  is the image's chunk; the model's method alone is in the minimal bundle.
- **One at a time**: an export takes the lane (`output`): a second waits behind it (`config.export.queue: 'wait'`,
  listed in `models.export.queue.waiting`) or is blocked while one is in flight (`refuse`, `struct.export.busy`).
  Cancelled only by its signal, between tiles (`aborted`); there is no `export.cancel`. Progress: the run's `onProgress`
  ("Rendering 4 of 16 tiles") and `models.export.queue`.

### Export

- **A dry run** returns the `ExportPlan` (`{ width, height, tiles, off, bytes }`), or the refusal as an `invalid` run
  with the bound in `detail.data`: `export.image` with `dryRun` where a view is attached (the manager asks `when` of a
  dry run too), `models.export.resolve(request)` with or without one (`{ refused, code, data }` for a refusal).
  `StructDryRunTable['export.image']` types it.
- **`plugin.models.export`** (view state, never saved): `request` (an `ImageRequest` and the output, image or
  animation), `plan` (its resolution, re-resolved when the look or the view's size changes), `preview` (`idle`,
  `rendering`, `settled`, `stale` after an edit or a re-resolve, the look's or the view's: EC-195), `queue` (the running
  export's tiles done of N, the waiting ones). `edit(patch)` is the Export view's write; the preview's state is the
  viewer's (its preview is the same path).
- **Files** (the `export-files` feature, default spec only: the minimal one carries none of it):
  `export.models { format?: 'mmcif' | 'bcif', selection? }` is v5's model export (each structure a file named by its
  label, its categories copied whole, its atoms where they are drawn: the tip's data, after a superposition's or a
  move's transform, a selection's loci remapped onto it; several zipped, a name again numbered; multi-model and coarse
  ones left out with a warning; `selection` the selected atoms, a structure with none left out; greyed with nothing
  loaded (EC-6), refused with nothing selected); `session.upload { name?, description? }` is v5's remote states' Upload
  (kept for an app that offers it; the Struct\* viewer does not: no state server there, viewer › Snapshots, Session):
  `session.save`'s tree, joined to its run by a group (a lane run composing another), posted as JSON to
  `<config.session.stateServer>/set?name=…&description=…` through the engine's asset manager judged in the run's own
  scope (an output runs beside the lane: the read policy's hosts, private network and bounds), without credentials, with
  the run's signal; it returns the state's own link `{ url: <server>/get/<id>, id }` (the id in the answer, else the
  newest entry of that name in `<server>/list`: v5's server answers nothing); blocked without a server (none by default)
  or with one not on https (a state is never sent in the clear, no mixed content), refused for a binary state. Both
  outputs: no step. The work is a chunk. Geometry (glTF/GLB, STL, OBJ, USDZ: v5's geo-export) is an extension's:
  `@molstar/geo-export-extension/struct` (`GeometryExport`, `export.geometry { format?, name? }`, output: what the
  canvas shows, its visible render objects, through the engine hook; blocked without a view, `struct.export.nothing`
  with nothing shown; the exporters chunks of their own). The plugin does not depend on it; the app composes it.

### Headless

- A view in Node is `attachCanvas(headlessCanvasHost({ width, height }))` (plugin › Lifetime): the same commands and
  models; the image is the same path, its PNG the same encoder.
- Its canvas says whether it draws text (`HostedCanvas.text`): the engine's labels need a 2D canvas for their font
  atlas, which Node has not, so a headless view there keeps the scale bar off (`applyDevice`). Why: its label threw from
  the font atlas, outside any command.
- Not built yet: waiting for a lost context's restore before an image; an image while the context is lost fails as the
  engine's read does (TODO).

### Animation

The `animation` feature (`src/features/animation/`, in the default composition; its runs a chunk, `run.ts`): v5's state
animations as commands, played on the engine's animation manager, whose frames the clock port steps (the same frames as
the canvas's; headless, a settle with `frames` steps them).

- **`animation.play { animation, durationMs?, loop?, structure?, axis?, origin? }`** (a view): `unwind` (v5's Unwind
  assembly: `structure` one structure, default every one), `spin` (Spin structure: `axis` `a`, `b`, `c` (the principal
  axes) or a vector, default `[0, 0, 1]`; `origin` a point, default the structure's center, v5's), `explode` (Explode
  units) and `interpolate` (the engine's state interpolation between the snapshots, `durationMs` each; fewer than two
  snapshots is `struct.animation.cannot`). `durationMs` is one cycle (default 3000; the interpolation's 2000); `loop`
  (default true) false plays unwind and spin once and stops. What plays stops first (the engine has one state
  animation); Spin structure is v5's with the transformer's axis and a loop that can end
  (`struct.animate-structure-spin`, `run.ts`), the others v5's own.
- **`animation.stop`** stops what `animation.play` started (the cells it made go with it); nothing playing is unchanged.
- **`plugin.models.animation.playing`**: which of them plays now, `unwind`, `spin`, `explode` or `interpolate`, read
  from the engine (`engineAnimation`, the bridge's): one that ends by itself (`loop: false`) is no longer playing.
- **The cells are a drawing**: the representation-state cells an animation makes carry its own tags (`animate-*`) and
  are transient (Engine › Transient cells) while it plays, so the run is no step and the document is what it was; the
  filter is installed with the animation's start and removed with its stop. Why: the frames move a transformer's `t`,
  and a step that kept them would restore a half-played state.
- The effects' own cells (Effects) carry other tags, and the animation never drives one: `animation.play` of unwind or
  explode while that effect is set is `struct.animation.effect-set` (take the effect off first), so a stop never leaves
  the document's cell at a frame's `t`. With no representation shown it is `struct.animation.cannot`, "Nothing shown to
  animate".
- A run that renders an animation (video export) plays the engine's animations through its engine hook (Ports):
  `engine/animations.ts` lists the exportable ones no feature registers for that hook; it is a module of its own, in no
  bundle but its importer's chunk.

## Loading

Every load is a command of the `data-loads` feature (`src/load/`, `src/features/data-loads/`): `data.load-entry`,
`load-url`, `load-data`, `load-files`, `load-trajectory`, `download` (v5's `Download` transformer at the tree's root:
the data node only, nothing parsed), `run-action` (an engine action of the tree's root, by id or name). Why: the UI, a
host and a link load by one path, with one undo step and one result.

- **One step**: a load is a `commit` run whose work is a group joined by its own signal, so what it composes (a
  representation preset, a session, a MolViewSpec) is the same step; a failure restores the checkpoint, nothing
  half-built (EC-51). What a load runs (`load/runs.ts`, `pipeline.ts`, `files.ts`) is loaded at the first load.
- **Exactly one source** (EC-244): `ids`, `url`, `data`, `files`, a trajectory part's `url` or `file`; none or two is
  `invalid`, `struct.data.source`, naming the field. The typed args say so too (a `TrajectorySource` is a URL or a
  file).
- **Every read through the read policy with the run's origin**: a URL is judged by the run's origin before it is read (a
  refusal is the load's result with its code), then read by the engine's manager in the lane run's scope. Redirects fail
  closed (the policy's `error`) until the network port judges each hop.
- **The result** (`LoadResult`): `made` (the new scene nodes by kind), `structures`, `skipped` (an entry or URL loaded
  already, EC-50: said, nothing loads, no step, unless `copy: true`), `issues` (a partial success says the count and the
  first). `data.load-files` adds `opened` (what each file became).
- **Structures**: the hierarchy the loads build (`default`: the first assembly, else the model; `model`; `all-models`,
  or `models: 'structures'`, a structure per model, F-TRAJ-5), or an extension's hierarchy preset (**Hierarchy**: a
  catalog preset of `kind: 'hierarchy'` with a `command`, run in the load's group with `{ trajectory, params, visuals }`
  and answering `{ structures }`, their look its own; listed in the loads' Hierarchy choice by its title: wwPDB's
  Chemical Component); another is `struct.data.no-hierarchy`. **v5's properties nodes** in every hierarchy, the
  built-ins' and an extension's: the model's custom-properties decorator after each model (`all-models` and the CCD
  hierarchy collapse it, v5's) and the structure's after each structure, v5's params; all the models' chains in one
  engine build and one commit (v5's builder helpers commit each cell: 1CRN × 100 models all-models, about 43 ms either
  way, the nodes free). Why: a custom property (ANVIL's settings, SB NCBR's charge set) is set as a param update of its
  node, so its undo and a session are too, and the engine recomputes what reads it; a node a load lacks (MVS, an older
  session) is inserted at the first set. A property a node's params do not name was never set through it, so it reads
  its defaults: v5's two transformers (`plugin/core`) set one the params no longer name (an undo of its first set: a
  lazy part's property is registered after the load, so the load's params never name it) or a node taken out names back
  to its defaults, and skip one whose owner unmounted. A stub's `session.properties` loads its part for a session whose
  node names one. An extension finds a node with `propertiesNodeOf` (`engine/properties-nodes.ts`), through the
  decorators above it: a move or a superposition inserts its conformation transform between the structure and its
  properties node. Then `structure.apply-preset` (when the look is composed) with `preset`, else
  `config.presets.defaultRepresentation`. A load's engine updates reach the scene at its transaction's end, so the load
  derives its structures first (`StructSceneModel.deriveNow`).
- **Entries** (`load/entries.ts`): ids in one text or a list, commas or white space, shorter than
  `config.data.minIdLength` dropped unless numeric (EC-53). The sources are v5's `DownloadStructure`'s, server by server
  and file by file (`config.data.entries`): PDB (PDBe with its `variant`: Updated (bcif), Updated, Archival; RCSB PDB
  with its `encoding`; PDBj), PDB-IHM (`encoding`, a PDB-IHM id padded to `PDBDEV_`), SWISS-MODEL, AlphaFold DB
  (`encoding`; its prediction API read first, the file its `bcifUrl` or `cifUrl`, a version suffix dropped), Model
  Archive, PubChem. A source is one template or one by provider (`url`, a host's plain source, read instead of
  `servers`), or `servers`, each one file or a choice (`{ arg, default, files }`); templates take `{id}`, `{ID}`,
  `{id_lower}`, `{id_hash}` (the PDB's divided folder) and a load's values (`{detail}`). The server is `provider`, else
  `config.data.providers.pdb` where the source has it, else its first; one the source lacks is
  `struct.data.unknown-provider`, never a fallback. An id is letters, digits, `_`, `.`, `-`, never `..`
  (`struct.data.bad-id`, `field: ids`), checked before and after a source's `idOf`. Why: an id must never change the
  template's path, query or host. Each download is named as v5's (a file's `name` template, PDB-IHM's `labelOf`: "PDBe:
  1tqn (updated cif)", "RCSB PDB: 1tqn (bcif)"). Maps (`config.data.volume.sources`) are v5's `DownloadDensity`'s the
  same way, by v5's ids, in its order, `pdb-xray` the default: PDBe's X-ray maps (`type`: 2Fo-Fc, Fo-Fc), the EMD and
  X-ray density servers (`pdb-emd-ds`, `pdb-xray-ds`: PDBe, RCSB PDB, `detail`), then EMDB's files; the plugin's earlier
  ids (`xray`, `emd-ds`) are accepted (`VolumeSourceAliases`). Why: v5's details as they were (the author's rule).
- **Params** (`features/data-loads/params.ts`): each load's params are v5's action's, flat, with v5's labels,
  descriptions and defaults (a source's example id is the ids' default), following `source` and `provider` (`reshapes`).
  They are the one definition: a form draws them (Home arranges them in v5's shape, viewer › Home), a host's args are
  checked against them. v5's `options`: `type` (the structure type before a model is read: auto, model, symmetry mates,
  symmetry by indices or by assembly; it wins over `assembly`), the representation preset (`preset`), `asTrajectory`
  (every mmCIF entry one trajectory, one blob read; on a source not of mmCIF files each entry loads alone and the result
  says so, `struct.data.no-trajectory`), `visuals` (`false`: no preset, no reader visuals). The type's groups carry v5's
  common params, the bonds the engine's providers' choice, and `symmetry-assembly`'s generators v5's editable list; the
  preset options keep their groups. `data.load-url` is v5's `DownloadFile`: its format the registry's first by default,
  then `zip` (each file of the archive) and `gzip` (the file inflated), both opened by the files dispatcher, `auto` an
  added option; `binary` (v5's `isBinary`) false by default, `auto` added. `data.download` is v5's `Download`: `url`
  (its example the default), `label`, `isBinary` (hidden while `asResponse`), `asResponse` (true), `decompress` (auto);
  it reads through the read policy as any load and makes one data node, no scene node and no `loaded` (its result `ref`;
  the step is a change); a bare data node is not a load of its URL (EC-50). A trajectory's parts (`model`,
  `coordinates`) are v5's `LoadTrajectory`'s: a URL or a file (its picker taking the part's kind's extensions, v5's
  `accept`), a format (v5's first of the part's kind the default, `auto` added), `binary` for a model; `box` is the
  plugin's own, a host's (v5's `LoadTrajectory` has none: v5 gives a trajectory its boxes from an `.xsc` opened after
  it, which `data.load-files` does too). A value a form would not offer (a list of ids, a preset with params, an unknown
  source) widens its param, so the command's own check refuses it with its own code. `testing`'s `v5LoadActionParams`
  gives v5's actions' params over a plugin's engine, for tests that compare field by field.
- **`data.add-trajectory { model, coordinates, label?, preset? }`** (v5's `AddTrajectory`): a model or topology and
  coordinates the tree already has (its form's selects list them by label: what a `data.load-trajectory` or a read of a
  file left), as a trajectory: one step, its first model's structure built as every load builds it (v5's properties
  nodes, Loading › Hierarchy) and the preset. A ref that is neither is the form's own refusal (`invalid`).
- **PDB and GRO** are every loading composition's (the minimal's too): `data-loads`' `init` registers them with the
  engine from a chunk of their own (`load/formats.ts`).
- **Trajectories** (the `trajectory` feature): a model or a topology plus coordinates, periodic boxes optional (NAMD
  `.xsc`), one step. Its readers (PSF, PRMTOP, TOP, DCD, XTC, TRR, NetCDF, LAMMPS, XSC) and the rest of v5's structure
  files (CIF core, PDBQT, PQR, XYZ, LAMMPS data, MOL, SDF, MOL2: PubChem's entries are MOL) come from a chunk of their
  own, registered with the engine by `init`, so the minimal composition carries none. `trajectory.set-frame` (viewing
  that rebuilds the frame's data: `replacesData`), `play`, `stop`, `set-options` (v5's trajectory animation's params,
  flat, its defaults: `mode` `loop`, `palindrome`, `once`; `direction` forward or backward, a loop's or a single pass's,
  a backward one from the last frame down, as a single pass started at its end runs from its own first frame; `timing`
  `fixed`, a pass in `secondsPerPass` (1 to 120 s, v5's), `computed`, a frame each 1/`targetFps`, both skipping the
  frames a late tick missed as v5's phase does, or `sequential`, every frame at most `maxFps`; `playbackOptionParams`),
  `get` (read), `set-periodic` (a commit: whole, box, no jumps, off; no box: `struct.trajectory.no-box`). Playback steps
  on the clock port, outside a command, and skips a tick while a lane run or group is open (its frame would join that
  step); one frame update in flight, the latest asked wins (EC-111); one frame has nothing to play (EC-110).
  `plugin.models.trajectory` says what plays; `plugin.models.frames.of(structure)` each structure's frame
  (`{ frame, frames, periodic? }`, one frame without any; `periodic` when its frames have a box), read again at each
  write of the engine's data while some structure is asked for: what a frame row and the canvas bar show.
- **`loaded`** (plugin › Behaviors › Events) after a load that made something. A load that composes an open (a session,
  a MolViewSpec) leaves out what that open made: the open announced it with its own camera. Why: one event a thing made,
  so frame-on-load and properties-on-load run once.
- **Sizes before reads**: a file's `size` and base64's decoded length are checked against
  `config.security.bounds.dataFileBytes` (1 GB) before anything is read or decoded; detection sniffs a file's first 64
  KiB only; the dispatcher reads one file at a time.
- **`data.run-action`** runs engine actions, which may read around the asset manager: offered to `person` and `host`
  runs only (`struct.data.origin-refused`).
- **The chunk** of the runs is fetched at the first load; a failed fetch is `struct.data.chunk-failed` and is fetched
  again by the next load (`lazyChunk`).
- **Load actions** (`plugin.models.loadActions`, Home's wells): the built-ins whose command is composed (Download
  structure, Open files, Download density, Download file, Load trajectory, Download data (`data.download`), Paste data
  (`data.load-data`)), then the features' `loadActions` in composition order.

### Formats

`plugin.models.formats` (`FormatRegistry`, `load/registry.ts`) lists what the plugin reads now: the engine's readers
(its registry is the truth for them, mirrored), then the composed features' `formats` (the session's `.molsj`, `.molsx`,
`.molj`, `.molx`), then a lazy part's `stub.formats` (`lazy` until the extension host marks them `loaded`, EC-57). A
feature's format of an id the engine also reads is the feature's. The list is read again when the engine's readers
change (a feature's `init`, a runtime).

- **Detection**, in order: the format given (not `auto`); the name's extension (`.gz`, `.zip` looked through; several
  formats on one extension chosen as v5 chooses, after the first bytes are read: the engine's readers in its auto order,
  the first whose `isApplicable` takes them, so a `.cif` of fractional coordinates is CIF core and `.lammpstrj` the
  coordinates; then a feature's by its sniffer); the first bytes (each format's `sniff`, the engine's text CIF,
  BinaryCIF, PDB, SDF, MOL2 and CCP4 told by theirs); else `struct.data.unknown-format`, listing the known formats
  (EC-52).
- **A format another command opens** (`StructFormat.command`: `session.open`, `data.load-mvs`) goes to that command with
  its source, in the load's group. A map goes to `data.load-volume` when the volume feature is composed (plugin ›
  Volumes); a particle list's read params are the load's `params` (plugin › Particles).
- **A lazy owner's format** loads its owner first, then the file (F-LOAD-10, EC-54); an owner that cannot load fails the
  file `struct.data.lazy-format` naming the owner and why, nothing made; a later file retries.

### MolViewSpec

The `mvs` feature (`src/features/mvs/`, in the default composition): `.mvsj` (JSON with a tree) and `.mvsx` (a zip
holding `index.mvsj`) as formats, and `data.load-mvs` (`url`, `data`, `file`; exactly one, EC-244) running
`@molstar/mvs`'s loader on the engine. The runtime comes with the first load (`load.ts`, a chunk of its own), its engine
part (`MVSRuntimeRegistry` and the `MolViewSpec` behavior) as a lazy engine part (plugin › Engine › Lazy parts), undone
at the feature's disposal. Why: the minimal composition carries none of it.

- **Options**: `snapshots` (`replace`, or `append` to the engine's list, which the story follows: plugin › Session ›
  Snapshots), `firstSnapshot`, `camera` (`keep`, else the document's), `extensions` (`config.mvs.extensions`, on).
- **One step**, in the load's group; `loaded` with the document's camera (`LoadEvent.camera`) unless `camera: 'keep'`. A
  cell the document builds that fails fails the load, `struct.data.load-failed`; a text that is not a MolViewSpec is
  `struct.mvs.invalid` (EC-58).
- **Every read through the read policy with the run's origin**: the document's `url`/`uri` params are asked as the run's
  reads before it runs (a refused one is the load's issue, nothing half-built), then read in the run's narrowed scope.
- **MVSX**: its entries are read as `arcp://<archive>/<path>`. The archive's id is added to the security part's
  `archives` when the plugin opens it; the policy grants `arcp:` for those ids only, any other is `location-refused`.
  Why: an `arcp:` URL is the archive's own reads, never another's or a guess.
- **Names the runtime leaves to the app**: the color themes a document's color nodes name (`molstar_color_theme_name`,
  `names.ts`; under a `volume_representation`, a volume's) are registered through the look before the load (plugin ›
  Themes › On demand); one it cannot register is the load's issue (`struct.mvs.names-missing`) and drawn with the
  default. Why: a name the engine lacks is drawn by the registry's default (a secondary-structure cartoon in chain
  colors).
- **A step's canvas is the runtime's** (its reset to the engine's defaults, then the document's `canvas` node), shown
  through the look model (plugin › Canvas › Look and device): the picture is the document's, as in Mol\*.
- **Parity** (`_test/parity.test.ts`): each step of each example story (`examples/mvs-stories`, offline) draws as on a
  reference engine (`DefaultPluginSpec` and the `MolViewSpec` behavior): each representation's type, params and themes,
  the view's look and the look model's; a difference kept is listed with its reason.

### Opening files

`data.load-files` is the one dispatcher (`load/files.ts`): each file detected by its name, else its first bytes, before
anything loads; then in one step the first session (the others said, `struct.data.sessions-dropped`, EC-56), then the
MolViewSpec files (one load: the later files' steps appended, or only the first, `struct.data.mvs-dropped`), then the
data files, then the SeqViewSpec files (`data.load-svs`, when the `sequence` feature is composed; after the data, so
they link to what the gesture loaded), then the scripts whose format's command is composed (an extension's: the command
language's `script.open`, which puts the script in its console and runs nothing, EC-289). A script whose command is not
composed, or a format whose command is not, is `struct.data.unsupported-file`; an unknown file is an issue and the rest
still load (EC-55); nothing loadable fails as the first unknown did. A session sets the camera itself
(`LoadEvent.camera`).

## Sequence

The `sequence` feature (`src/features/sequence/`, the default spec only): one Seq\* viewer per plugin, made headless at
its first use (`plugin.models.sequence.viewer()`) from a chunk of its own (`runtime.ts`), so a plugin that never shows a
sequence loads none of Seq\*; a UI mounts this viewer. Why headless and in the plugin: the link, the sequence commands
and SeqViewSpec loading work with no UI (a host, a test).

- **Viewer**: the plugin imports `@molstar/seq-viewer/headless` only (Seq\*'s headless entry: the viewer made with no
  target, the ports' types, the structure link, the core's entries a headless spec lists), never its views or its
  default spec (which lists the UI's parts). The composition is the plugin's: the seq runtime and the core's layer
  types; the hover, navigate, select, addressing and editing behaviors; no story (a jump is a cut); its assets read as
  Loading says.
- **The band's structure** (F-SEQ-2): `sequence.show { structure | null }` (`view`, safe) describes a structure to
  Seq\*: each polymer entity a sequence (position `p` is `label_seq_id` `p + 1`; an id the entity lacks an `X`), each
  polymer chain a unit of the complex `/data/structure` (its `label_asym_id`, author chain, operator when the chain has
  copies, observed runs), a view of its letters. `sequence.behavior.follow` (on) runs it for the focused structure and a
  load's first structure. A description is the view's: no step. A structure removed clears the band (`structure` none,
  the description gone); `sequence.show` of a structure not there is refused (`struct.scene.not-found`). The last root
  given wins: a show (or clear) whose sources open after a later root was given (a show, a clear, a SeqViewSpec, a
  restore) sets nothing more. Why: a re-show out of band (a track's extension loaded, the secondary structure computed)
  ended after a later show and took the band back.
- **Link** (`describe.ts`, the side `structure-side.ts`): a `StructureSide` per linked structure over Seq\*'s
  `linkStructure`. A table from Seq\*'s units and positions to the engine's units and elements is joined once per
  structure (by `label_asym_id`, and the operator when the unit names one; a unit's position `i` is `label_seq_id`
  `start + i + 1`) and looked up per message; a new version of the same units (a trajectory's frame: same ids, hierarchy
  and elements) rebinds it in place, never rebuilds the table or the document (F-SEQ-7). Out of Seq\*: its hover as
  `hover.set` from the `sequence` surface, its clicks on a residue or a feature as the `sequence` surface's click
  gesture (the composition's select behavior with `clicks: 'pick'`, the side's `pick` with the modifiers held and the
  click's count: `input.gesture` with its atoms, so the pointer input makes them a target at the selection's level and
  the bindings decide it as the canvas's, its double click `sequence.dblclick`; Events › Bindings; Seq\*'s own
  double-click on a residue unbound, its own clicks never fall back to a set), its unobserved residues inert
  (`selection.unobserved: inert`: no hover, no drag paint; nothing was modeled there), what Seq\* selects itself (a
  drag, a key) as `selection.set` (`selection.clear` when it clears), its jumps to a Location as `focus.set`, each run
  as `person`; into Seq\*: the hover model's current hover (not the `sequence` surface's), the selection's atoms of the
  structure, the focus in it. Echoes are the link's to drop (by value, Seq\*'s `linkStructure`); the side filters none,
  so a selection cleared and made again in 3D lights the band. The marks (Interaction › Channels) light the band too:
  the side's `onChannel` gives the union of every owner's marks of a tone in the structure, as Seq\*'s highlight
  channels `struct-mark-primary` and `struct-mark-secondary` (`MarkChannels`), the secondary less the primary (one tone
  a residue, as in 3D), named by the marks' `name` ("Aligned range") in its legend when every mark of the tone carries
  the same one (owners that differ, or a mark with none: the loci are all theirs), else "Marked (primary)" and "Marked
  (secondary)", each in its tone (`CanvasModel.markTones`, the engine's defaults without the canvas feature), sent again
  when a tone changes. A frame rebinds; only a scene change (a structure added or removed) walks the structures again
  for an unlinked SeqViewSpec. Measured at 50,000 residues (20 chains): described in 5.5 ms, the table in 3.3 ms, a
  hover's lookup 1.3 µs (3D to the band) and 0.7 µs (back).
- **Size gate**: Seq\*'s (`config.sequence.syncLimits.hover`, `select`: its `DefaultSyncLimits`) on the band's
  positions, and the same limits again on what reaches the structure, every copy counted (`lociOfTarget`: 100 positions
  of a row standing for 60 copies are 6,000 residues; past them whole chains, or nothing with `skip`). Why: the limit is
  on residues reaching the structure; Seq\* sees one row. A row's copies share one join and one index set a hover (no
  list and sort a copy: `link.quick.ts`, 24 KB a hover down to 5 KB). A structure of more than
  `config.sequence.syncLimits.residues` (50,000) polymer residues links whole chains only
  (`plugin.models.sequence.wholeChains`, the band's "whole chains" line).
- **Loading** (F-LOAD-8): `data.load-svs` (`url`, `data`, `file`; exactly one, EC-244), formats `svsj` (a SeqViewSpec
  tree as JSON, its root `spec`) and `seqx` (Seq\*'s archive, read by its `readArchive` with its bounds). One step (a
  spec loaded is a change even when no scene node is made): the structures an archive carries open as files
  (`data.load-files` in the load's group), then the spec, then the link. A complex links to a loaded structure that has
  every polymer chain it names and, when it has a name, that entry id; one matching nothing loads anyway, is said
  (`struct.sequence.unlinked`, `plugin.models.sequence.unlinked`) and links when the structure arrives (EC-59). The
  model's issues are the load's (`struct.svs.issue`); a text that is no SeqViewSpec is `struct.svs.invalid`.
- **Reads** (plugin › Security › Files): a document's sources are read as its file's, never as the person who dropped it
  or another run's origin. A JSON spec's locations (its sources' `uri`, `index`) are asked once for the whole file
  before anything changes (`fileScope`), then read through the read policy as `file` with the hosts that allowed
  (`policyReader`); an archive's reads stay in it: a name that is no entry fails, never read elsewhere. Where a document
  reads (its archive, its scope) is part of the `sequences` checkpoint: an undo, and a load failing after it set them,
  bring the previous one back.
- **History** (F-HIST-2): one stack. Seq\*'s history port is the plugin's: an edit runs as `sequence.edit` (a `commit`
  run: one step labelled by the edit, logged, refused while the history is busy, `struct.sequence.edit-refused`), its
  commits counted by the `sequences` checkpoint level (the spec's commit and what the band shows); a refused patch fails
  the run, which restores the checkpoint. A whole root the plugin sets (a description, a load, a restore) is never a
  change outside the history; one Seq\* makes outside any run invalidates the earlier steps (`invalidate`). A restore
  brings back a loaded SeqViewSpec, or the description of the structure the band shows now (its edits); otherwise the
  band keeps the structure it shows, else the one saved, else the first loaded, else nothing (an undo never moves the
  band). An edit during a lane run (a slow load) joins that run's step (plugin › History, the runner's rule): undone
  with it. An agent's turn or a gesture is the run's `gesture` (`sequence.edit` coalesces): one step; the plugin has no
  `agent` origin, so an agent's edit runs as the person's.
- **Band** (`band.ts`, eager and small; Seq\* loads only when the band shows something): per structure the chains shown
  (`label_asym_id`), apart (a section a chain, the chain a block of it: named on its ruler's line, as together; a
  section of a unit alone is a strip with no name) or together, the tracks in order (the built-in ones `ruler`,
  `letters` and `secondary`, named Ruler, Residues and Secondary structure; default all three, in that order) and the
  letters' scheme (Seq\*'s, by name; `default` the alphabet's own). Together is one section of the complex, a block a
  chain (`copies: 'each'`, never Seq\*'s merged `×N` block: Seq\* merges every chain with copies, two included, the
  plugin only past `CollapsedCopies`, its row joined to the copies by the link) on one row under one ruler. A chain of
  `CollapsedCopies` (10) copies or more (an assembly's: one chain under its operators) is one block for them all, its
  first copy's row naming no operator, labelled with the count (`A ×60`): the link joins it to every copy, so its hover
  and its selection (the one click model) mark every copy it stands for; Every chain apart is a section a chain, its
  copies collapsed as together (a section a copy would be 18,000 on a 60 × 300 assembly); distinct chains of one entity
  stay blocks of their own. Why: sixty blocks of one chain read wrong together, and a row that stands for sixty copies
  marks them all (the author, 2026-12-01: "selection too, mark all copies"). The secondary structure is `ranges` rows
  (positions `label_seq_id - 1`, `category` helix, strand or turn), an element of Mol\*'s computed assignment where the
  structure has it, else the model's own (`struct_conf`, `struct_sheet_range`; a file's bends are turns, a computed
  one's are not), described only while its track is shown. Rows are computed once a chain's copies (its entity and
  invariant id), a node a unit on it (`ss-u<i>`), the copies sharing their rows. Why on the unit: a node on the molecule
  is every unit's of it, so an element hovered would light every copy (a residue lights one); the collapsed copies above
  keep the nodes few (an assembly of 60 copies is one unit). A structure with no computed assignment yet gets one
  attached (the cartoon's own computation, made once; DSSP where the file has none) and is described again with it when
  it still shows (a settle waits). Why: the band shows what the cartoon draws, and a file without helices and sheets is
  not left blank. Why the complex on one row: Seq\*'s complex layout is the band's point (the author: chains on one
  track as a complex, not a line each). The text view (the `text` and `compact` styles) is one section of the complex,
  its column centred (`align: center`), its lines whole groups of 10 (Seq\*'s default `group`) across the width, one
  numbering (each line's first and each group's end; the band's ruler track left out of it, its ticks would crowd them);
  it has no `height`: the host's room fills it (Seq\*'s `setFillHeight`), and `compact` shows it in Seq\*'s compact
  density (`setTextDensity`), the view's choice as the style is. `plugin.models.sequence.chains(structure)`: its polymer
  chains (`label_asym_id`, author id, entity description), each once in its order, what `set-chains` takes (a
  checklist's rows; cached by the structure's data); `chainsOf(structure)` the same as a state, read again at each write
  of the engine's data (one asked before its data waits for it; a structure gone leaves none held), and `shownChains`
  the shown structure's. The band's commands are the command menu's Sequence group (`sequence`).
  `sequence.set-chains { structure?, chains: 'all' | ids, apart? }` (a chain the structure's polymers lack: `invalid`),
  `sequence.add-track`, `sequence.remove-track`, `sequence.set-tracks { structure?, tracks }` (the tracks in order, one
  step: Show all; an unknown track: `invalid`), `sequence.set-colors { structure?, theme, params? }`: each a `commit`
  (`plugin.models.sequence.bands`, the `sequence-bands` checkpoint level, restored before `sequences` so a description
  made again reads its band), the structure the band shows described again; `structure` defaults to it (none shown and
  none named: `struct.scene.not-found`); a band set for a structure not shown waits for it. `sequence.set-style`
  (`none`, `text`, `tracks`) and `sequence.set-legend { visible }` are the view's (`view`, safe;
  `plugin.models.sequence.style`, `legend`, never saved; the legend off by default): the UI that mounts the viewer draws
  them. A described structure has two views of one description, tracks first and `text` (lines of letters) second, the
  text view one section of the complex whatever `apart` says (one more section, never every chain's again); the style
  shows one (`viewer.view.show`), so a style is never a change of the spec. Why: the spec is the document (the
  `sequences` level); a view's run must not move it. `sequence.follow { on }` is `behavior.set-enabled` of
  `sequence.behavior.follow`. The scheme's name is not checked (Seq\*'s registry is not in the headless entry): an
  unknown one is drawn as Seq\* draws it.
- **Tracks** (`sequenceTracks` on a feature or an eager extension, read once at creation, as `labels`; `bandTracks`):
  the band can show the built-ins (`ruler`, `letters`, `secondary`), then each composed part's tracks in the composed
  order (`plugin.models.sequence.tracks`: id and label; `sequence.add-track` and `set-tracks` accept them). A track's id
  is a Seq\* id (`<owner>_<name>` or `<owner>.<name>`: letters, digits, `_`, `.`, `+`, `-`); its `layer({ structure })`
  is the Seq\* layer it draws, asked once a description (`data`: the structure's, none while it is not loaded); with
  `values` (a list a polymer entity, a value a sequence position) the band describes a Seq\* `values` node on each
  entity's sequence and draws the layer over it. Why: a layer names its data by address, and only the band's description
  holds the sequences' addresses (a layer of a type Seq\* has not draws nothing, silently). A lazy extension's tracks
  are its stub's (`stub.sequenceTracks`: id and label), listed from creation; `sequence.add-track` and `set-tracks`
  naming one load the part first (a failed load fails the command, the band unchanged), and its layer is the loaded
  part's. A provider's `auto(data)` adds its track to a structure's band while none is set (the confidence track for a
  model with a confidence score). A lazy part's track a band draws before the part is in (a default track, a session's
  band) loads the part, then the band is described again: not a failure; a failure is said again after a track drew.
  Why: a band shows a track without the extension in the start bundle. One that throws, or a track in a band no part
  provides (a session from another composition), is left out and said once a track (`struct.sequence.track-failed`, a
  warning; EC-123); the band and its other tracks are kept.
- **Kinds** (`SequenceBand.kinds`, `bandKinds`): the non-polymer kinds the band shows, each on or off: `ligands`,
  `ions`, `water`, `sugars` (`BandKinds`). A new structure's band shows the ligands (`DefaultKinds`), the others off.
  Why: what binds is what a sequence is read beside (the author, 2026-12-02: "showing ligands in the sequence bar");
  hundreds of waters and ions say nothing on an axis, a click away. A band without `kinds` (an older session's or
  step's) shows none, `everything: true` every kind; the next kinds change writes `kinds` and drops `everything`. Why:
  an older session keeps the look it was saved with. A shown kind's units are described as Seq\* molecules (`class`
  `ligand`, `ion` for single-atom residues, `water`, `branched`: its residues the unit's component codes in order), a
  unit each (its chain, its author chain, its operator where the chain has copies), a chip, shown in the complex's
  section after the polymers in Seq\*'s class order (`branched`, `ligand`, `ion`, `water`). **They follow the chains
  shown**: a unit shows while a polymer chain of its author chain shows; a unit of an author chain with no polymer
  (water of no chain) while any chain does; chains None, none. **Copies collapse as a chain's do**: a chip's chain of
  `CollapsedCopies` copies or more is one chip, its first copy's, naming no operator (the link joins every copy: its
  hover and selection reach them all), its count after its label (`HEM ×60`). **Its label**: its component where its
  residues are one (`REA`), with its chain where that component is on more than one chip of the band (`ZN · F`), else
  its chain. Why: three `ZN` side by side cannot be told apart, one `REA` needs no chain. Every chain apart, a chain's
  chips (its author chain's) follow it in its section, the rest a last section (`others`).
  `sequence.set-kinds { structure?, kinds }` (a `commit`, one step; the list in `BandKinds`' order, duplicates dropped;
  the kinds read already: no step; an unknown kind or a non-list: `invalid`). Why a list and not a kind and its switch:
  one shape with `set-tracks`, and a menu's toggle is the list with or without its kind. v5's Everything is
  `sequence.set-everything { structure?, on }`: every kind on, or none (v5's Polymers), written as `kinds`. Linked as a
  polymer is (`describe.ts`): a molecule's position is its unit's residue in order, so hovering or selecting its chip
  lights its atoms and the atoms' residue is its chip. Why a band option and not a mode: the chains shown, apart and
  tracks are the polymers' and stay; v5's Chain and Polymers are `set-chains`. A chip per heavy atom (Seq\*'s `atoms`
  form) and the contacts' arcs are not built (`packages/struct/TODO.md`).
- **Not built**: track order and visibility apart from removal, ensembles (`config.sequence.ensemble`),
  `config.sequence.maxChains` and `keysOnConflict`, Seq\*'s commands under `sequence.*`, the `sequences` session level's
  save and open (the `sequence-bands` level is saved and opened, with `sequences`: the bands of the structures loaded).

## Volumes

The `volume` feature (`src/features/volume/`, in the default composition, not the minimal one): the engine's map readers
(CCP4/MRC, DSN6, Cube, DX, density-server CIF), the volume representations (isosurface, direct volume, slice, dots,
segments) and their themes, and the volume and streaming transforms, registered by `init` from a chunk of their own; the
runs from another, at the first run. Why: the minimal composition carries none of it. The readers' and volume
transforms' definitions are the feature's `session.transformers` (plugin › Session › Data), so a session holding a map
opens again; their parsers come with them into the feature's eager part (+26 kB gzip on the default composition), a lazy
session language being a TODO.

- **`data.load-volume`**: exactly one source (EC-244): `{ source, id }` (`config.data.volume.sources`: `xray`, `emdb`;
  an unknown source is `struct.data.unknown-source`), `url`, `file` or `data`; one step, the load's result and `loaded`.
  Each volume of the file (or `entry`'s, the others' cells gone in the step) gets an isosurface at `isoLevel` (default
  `config.data.volume.isoLevel`, 1.5 σ; `unit: 'sigma'` is relative to the map's sigma). A file or data past
  `config.data.volume.maxBytes` (data's size counted before decoding: UTF-8 bytes, base64's decoded length) is refused
  before it is read, and a URL's read is bounded by it (it stops there): `struct.volume.too-large` (EC-352);
  `mode: 'whole'` reads it anyway. A format that is not a map is `struct.volume.not-a-volume`.
- **Any load of a map goes there**: `data.load-url`, `load-data`, `load-files` route a format of category `volume` to
  `data.load-volume` (its source and format passed, in the load's group) when the feature is composed. Why: one level
  and one bound for every way a map arrives.
- **One node per map**: the map cell (`VolumeFrom…`) is the `volume` node; its decorators (custom properties, a
  transform, a color volume, instances) are plumbing, the representations hang from the last one (`NodeDecorators`,
  `tipOf`). Removing a map removes the data and parse cells it alone hangs from (`ownChain`).
- **Commands**: `volume.add-representation` (`{ volume, type, params? }`: `isosurface`, `direct-volume`, `slice`,
  `dots`, `segments`; `params` the type's, `colorTheme` and `sizeTheme` as `{ name, params? }`; returns its ref),
  `set-representation` (a type change keeps the params both types have and the themes; the transfer function is the
  direct volume's params; `{ path, value }` sets one param as `representation.update` does, an inspector's form, a
  type's name resetting its params; coalesced: a drag is one step), `set-isovalue` (a map: each of its representations
  that has a level; or one representation; coalesced by id), `set-visibility`, `remove`, `color-from`
  (`{ ref, source }`: the representations' color theme `external-volume` over `source` by ref, `null` back to `uniform`;
  itself is `struct.volume.color-self`), `transform` (a `VolumeTransform` decorator, a column-major `Mat4` as 16
  numbers; else `struct.volume.bad-matrix`; a volume under a structure or model, the density streamed for it, is
  `struct.volume.streamed`: it is the structure's to move), `list` (read), `get-streaming` (read, below). Each is
  desired state: the same write twice is `changed: false` (EC-9).
- **`plugin.models.volumes`**: each map node with its statistics (min, max, mean, sigma), its histogram
  (`config.volume.histogramBins` bins over min to max, computed once per map object), its grid's samples and voxel size
  (Å, the first axis), its representations and their summaries (`levels`: the engine's type, the iso level in map units
  and whether it was set in σ, the uniform color, the eye); read again only when an engine update touches a volume's
  cells. Why the summaries: a Scene row shows a representation's type, level and color without reading its node. The
  summaries' code (`summaries.ts`, the engine's grid types) comes in the engine's chunk at `init`, not in the start.

### Streaming

`volume.set-streaming`
(`{ structure, on?, view?, radius?, detail?, box?, dynamicDetail?, selectionDetail?, channels?, retry? }`, a commit)
runs the engine's density streaming on a structure: off removes its streaming cells; on makes them
(`InitVolumeStreaming`, the server `config.volume.streaming.server`; none is `struct.volume.no-server`) when the engine
judges the structure has a map (`struct.volume.no-density` otherwise), then sets the behavior's view (`auto`,
`selection`: around the focus, `camera-target`, `cell`, `box`: v5's static box, `box`'s corners, the structure's bounds
by default; corners given make the view `box`, bad ones (a zero size, `null`) `struct.volume.bad-box`, with another view
`struct.volume.box-view`), radius (Å around a selection; around the camera v5's fraction of the field of view, 0.5),
detail, v5's view params (`dynamicDetail`: around the camera the least detail inside, 0; `selectionDetail`: `auto`'s
around a selection, 6 at most the server's) and the channels (by the engine's names: a level in σ, v5's color, opacity
and wireframe) and their eyes. A view switched to starts from the engine's own defaults
(`VolumeStreaming.createEntryParams`), the selection's radius `config.volume.streaming.radius`. A header that fails is
`struct.volume.stream-failed`, nothing half-built; `retry: true` makes the cells again.

- **Nodes**: the streaming's info cell is its structure's `density` node in the structure's Other group, each channel's
  visual a `density-channel` node under it (`2Fo-Fc`, `Fo-Fc(+ve)`, `Fo-Fc(−ve)`, `EM`), the behavior cell between them
  plumbing; the kinds are registered by the feature's `init`, from a chunk, on the scene model: neither the minimal
  composition nor the app's start carries them.
- **`volume.get-streaming { structure }`** (a read) is what the Density row and its form show: `offered` (the engine's
  judgement `set-streaming` uses: one model and an entry id, EC-119), on or off, `state` (`off`, `waiting` for its first
  data, `on`, `failed` with the info cell's message), the entry's kind and id, the server, the view, radius and detail
  (a box's corners, the camera's dynamic detail, `auto`'s selection detail), the server's detail levels' words, and each
  channel (its node, eye, level in σ, color, opacity, wireframe, the header's statistics of its values for a histogram's
  axis, and the histogram of the region read now: `config.volume.histogramBins` bins over the header's range, computed
  once a region, none before the first). A region is read for a new view, box, radius or detail only: a level, color or
  eye edit updates the behavior cell, whose query is answered by the engine's cache (25 entries) for the same box and
  detail, the visuals made again locally. It returns `plugin.models.density`'s value (committed ⊕ pending, Models ›
  Overlay).
- **`volume.boxify-streaming { structure }`** (a commit; v5's Boxify): the box the around-the-focus view holds now
  (`selection`), grown by its radius, becomes the view `box` (`get-streaming`'s `view`): the density stays where it is
  while the focus moves. Refused, `struct.volume.not-boxable`, when the density is not streamed, is not around the focus
  or the focus has made no box yet. Why a command of its own: `view` names the engine's regions that follow something; a
  box is a place, made from the one it replaces.
- **`plugin.models.density`** (`DensityStreams`, `features/volume/density.ts`): each structure's streaming as
  `get-streaming` reads it, committed by every `get-streaming` and at the end of every `set-streaming` (read again after
  an engine change outside a run: Undo), an equal read keeping the value as it was. `edit(structure, channel, field)` a
  channel field's transaction (`on`, `level`, `color`, `opacity`, `wireframe`), sent as `set-streaming { channels }`
  with its gesture (`set-streaming` coalesces: a drag is one step); a level re-makes its visual, so it is sent once at
  the release (`live: false`), the rest live. `committed(structure)` the engine's.
- **`plugin.models.densityRegions`**: by structure, a count of the regions its stream has read, moving as each arrives
  (a new data object on the stream's behavior: a level, color or eye edit keeps its data and counts none), its entry
  gone with the stream. Why: a new region changes no node (the cells keep their objects), so a view that shows the
  region's histogram reads `get-streaming` again on it.

- **Reads through the read policy**: the engine's own `fetch` (the server's header, the EMDB and PDBe APIs) is answered
  by its asset manager in every composition (the security feature's `routeEngineFetch`, plugin › Security › Policy), so
  the policy judges it as any read; the data queries are the engine's `managers.asset` reads already.
- **A stream reads as the origin that set it up**: the run that turned it on binds its entries' locations on the server
  to its origin (`bindScope`, by the stream's info cell: off, an undo or its structure removed unbinds them, a redo
  binds them again), so a later query (a focus, the camera, a query firing during another run, a link's) is judged as
  that origin, never as whichever run holds the lane. A person's grant covers the person's stream; a stream set up by a
  `url` origin cannot read past that origin's grant. Why: a run's origin travels with the run, never the lane's
  (Security).
- **Around the camera, headless**: the `camera-target` view reads the camera model of the main view
  (`plugin.models.camera`, pending with no view; the frame's aspect the view's size, else `config.camera.headlessSize`),
  given to the engine's behavior (`VolumeStreaming.setCamera`, from the feature's engine chunk), never the canvas:
  streaming needs no view. Without the camera feature the engine reads its canvas (Mol\* 5.x); no canvas either streams
  the whole cell. Why: the model is the camera's one owner (plugin › Canvas › Camera), and a headless plugin streams as
  a viewer does.
- **A stream that goes drops its queue**: the engine's behavior, unregistered or disposed, drops its queued query,
  aborts the read in flight and releases its `streaming` pending work at once; a job already past the queue updates
  nothing, and a read that ended first is neither parsed nor cached. What reaches it: off, an undo or its structure
  removed unregister it only once the engine's state queue gets to the removal, which waits behind a read in flight (the
  read is the state update holding it), so through them the read completes and its queued follower is dropped, never
  aborted; the plugin's dispose does not unregister the data tree's behaviors (the engine's dispose unregisters the
  behavior tree's only): the stream's read scopes end its reads. The abort is reached by a direct `unregister` or
  `dispose` of the behavior. Why: a cancellable state queue would be a third engine change (TODO).
- **Settle**: a run that changes the view waits for its data (the old density kept until the new one arrives); the
  behavior's own queries (a focus, the camera) are `streaming` pending work until the last queued has run. Tests hold a
  fixture read and see `settle` wait for it.

## Effects

The `effects` feature (`src/features/effects/`, in the default composition): v5's structure effects that had no state
action, as commands of one step each (their runs a chunk, `run.ts`; their transformers listed for the session).

- **`structure.explode { target?, t? }`** and **`structure.unwind { target?, t? }`**: each representation of the
  target's structures (default the current ones) gets v5's `explode-structure-representation-3d` or
  `unwind-structure-assembly-representation-3d` cell (`t` 0 to 1, default 1; a transformer's own default is 0, the start
  of its animation); the same again changes nothing, `t: 0` takes the cell away. No representation is
  `struct.effects.no-representation`, except taking the effect off (`t: 0`, all strengths 1), which is unchanged.
- **`structure.theme-strength { target?, overpaint?, transparency?, emissive?, substance?, wiggle? }`**: v5's
  `theme-strength-representation-3d` per representation, each strength 0 to 1 (default 1, v5's); a kind not given keeps
  its strength, all 1 takes the cell away.
- **`structure.bounding-box { target?, on?, radius?, color? }`**: v5's `structure-bounding-box-3d` under the structure
  (under its conformation transform, so a moved structure's box moves with it), a shape in the scene (radius 0.05, color
  red, v5's); `on: false` removes it.
- Their cells carry the tag `effect:<name>`: the animations' own (`animate-*`, plugin › Canvas › Animation) are another
  place, so a played animation never takes a set effect away. Why: undo restores exactly what was set.
- An effect is its representations' cells at the time it is set: a representation added later does not carry it (v5's
  transformers hang from a cell as these do); set it again.

## Particles

The `particles` feature (`src/features/particles/`, in the default composition, not the minimal one): the engine's
opt-in particles registry (the particle formats of the Loading section, the four representations and their themes, the
list and tile transforms, the frames' animation) registered by `init` from a chunk of its own; the runs from another. A
list loads like any file through `data.load-*`.

- **The source form**: a load's `params` are the format's read params, written on the list's cell before anything draws
  it; `particles.set-source` (`{ ref, params }`) writes them again on the reader's cell (a list's own, or its
  trajectory's for a list of frames): the list is read in place, its node, representations and eye kept.
- **One node per list**: the reader's list cell is the `particles` node; its decorators (targets, a transform) are
  plumbing; its representations are `particles-representation` nodes, its cell (`ParticleListUnitcell3D`) a
  `particles-cell` node under it while drawn (a list without a box gets the engine's `Null`: no node). Its data, parse
  and trajectory cells are hidden.
- **Commands**: `add-representation` (`{ list, type, params? }`: `spacefill`, `orientation`, `fibers`, `target`),
  `set-representation` (a type change keeps what carries over; `params` hold `colorTheme`, `sizeTheme`; or one param by
  `{ path, value }`, as `representation.update`, a drag's runs coalesced: an inspector's form), `set-targets` (Targets,
  below), `read-list` (a read: the source form's params and definition on the reader's cell, the tiles' and the
  playback's values: what the list's inspector edits), `set-source`, `set-frame`, `play`, `stop`, `set-options`
  (viewing), `set-unit-cell` (`{ ref, visible?, color?, opacity? }`: made when shown and the list has a cell),
  `set-tiles` (a list read by tiles: `follow`, `budget`, `maxParticles`, `occlusion` on its tiles views; else
  `struct.particles.no-tiles`), `stream-tiles` (transient, unrecorded), `focus` (`{ ref, particle? }`: `camera.set` on
  the list's bounding sphere or one particle, `config.particles.focusRadius` around it; past the list
  `struct.particles.no-particle`), `transform`, `reset-transform` (a `TransformParticleList` decorator),
  `set-visibility`, `remove`, `list` (read).
- **Frames** (a list read from a trajectory: Simularium): the list cell's frame, written with one update in flight, the
  latest asked winning (EC-111); viewing, never an undo step (`replacesData`). A list without frames is
  `struct.particles.no-frames`, a frame past them `struct.particles.no-frame`. Playback on the clock port as a
  trajectory's (`config.particles.playback`), skipping a tick while a lane run or group is open; playing a list stops a
  structure's playback (one player at a time).
- **A list's targets** (F-PART-2): `particles.set-targets { ref, targets: [{ target, source }] }`, each target by its id
  or its name (a target without one by its id as text; else `struct.scene.not-found`), its source a PDB entry
  (`{ pdb }`: read from the PDB's source `config.data` reads, `config.data.providers.pdb`; an id that would change its
  URL `struct.data.bad-id`, one the PDB lacks a failed target), a URL (`{ url, format? }`: asked of the read policy
  before anything is read, as a load's, refused with its code and reason; a PDB entry's URL too) or a file
  (`{ file: { name, bytes }, format? }`, its size bound by `config.security.bounds.dataFileBytes`), or `null` for the
  format's own; one step, on the engine's targets decorator (`ParticleListWithTargets`: made, updated, removed when none
  is left), so the node, its representations and its eye stay. A target now drawn on a list that draws none gets a
  Target representation, its spheres then drawing the rest (`excludeTargets`). Refused for a list read by tiles
  (`struct.particles.targets-blocked`: its pack's, EC-374). A source not read leaves the list `ok` and that target
  `failed` with its issue (`struct.data.load-failed`, its URL redacted: a warning `models.particles` says once each time
  the target turns failed, by a run, an undo or a session alike): the engine skips a source it cannot read, so the
  target keeps the format's object or none, and its particles stay spheres (EC-373). Why a decorator: a target is a fact
  of the list, never a node.
- **`plugin.models.particles`**: each list's facts (the format, the count in the shown frame, orientations, fibers,
  entities, compartments, the attributes with the list's own ranges, its cell), its targets (id, name; the source:
  `format` with nothing given, else the given file's name, PDB id (read back from the decorator's URL by the PDB
  source's template, so a session names it again) or URL; the state: `none`, `loading` while the decorator reads, `ok`,
  `failed` with its `error`), its representations with their type, color theme in words and uniform color
  (`representationInfo`), its frames and playing state; facts computed once per list object, no pass over the particles;
  read again only when an engine update touches a list's cells.
- **Tiles follow the camera**: `particles.behavior.tiles-follow-camera` (plugin › Behaviors › Default behaviors) runs
  `particles.stream-tiles` on each change of the default view's camera model (mirrored at most once a frame) while
  `models.particles` holds a tiled list (`tiled`), one in flight; with none a move runs nothing (no run, no chunk, no
  allocation: `tiles.quick.ts`); a pass steps each following tiles view the engine judges behind the camera
  (`isParticleTilesViewBehind`).
- **Reads**: a list's file is read whole through the asset manager (the read policy); a particle pack is not read by
  range from a URL (the engine's range reads fetch directly: not offered until they move onto the manager).

## Session

One tree in one language, `molstar-session` (`src/session/`), on `@molstar/core/repr`: levels `data`, `scene` (component
options, interactivity, the look by view), `behaviors`, `sequences`, `selections`, `view` (cameras by view id, the
current step), `snapshots`, `assets`. Committed: data, scene, behaviors, sequences, selections; saved, not undone: view,
snapshots, assets. `plugin.models.session`: the placeholders, the last open's report, the summary. What saving and
opening run (the language, codecs, patches, the archive) is `session/io.ts` (`@molstar/struct-plugin/session/io`),
loaded at the first save or open: a plugin that never saves carries none of it (+13 kB eager, 110 kB lazy, gzipped). The
`session` feature brings `session.save` (output), `session.open` and `session.clear` (commit: one undo step; clear asks
first, `struct.session.confirm-required`); `sequences` and `selections` are written by their areas. A save may carry
v5's `image` and `durationInMs`: `thumbnail` (a PNG data URL the caller made, at most 1 MB, checked in the save's chunk:
`struct.session.bad-thumbnail`) and `durationMs`, in the root as `thumbnail` and `duration-ms`. v5's `canvas3d` and
`interactivity` are the `scene` level's; its `canvas3dContext` is not saved (the device is never the session's), nor
`animation` (no animation yet).

- **Levels**: a checkpoint level with a `session` descriptor (`CheckpointSession`: its node kind, its items' kind and
  param, the save's include it goes with, ids as refs or not, its value as items and back) is a level of a saved
  session; save and open walk the checkpoint levels (one registry). A save writes each non-empty one; an open restores
  each the session has and leaves one it lacks as it is (as the core's levels), or restores its `absent` value when it
  names one and the session holds the level's include (its `scene` node: v5's do; the palette's legacy, EC-316; a
  session saved without the include leaves the level as it is); `session.clear` empties them (`value([])`), and a level
  as cleared counts as empty. A root level whose feature this composition lacks is kept opaque
  (`plugin.models.session`'s part, a checkpoint level of its own) and saved back unchanged (EC-141), one
  `struct.session.unknown-kind` issue each on open. `camera-views` (the camera's named views, with `camera`),
  `sequence-bands` (the bands of the loaded structures, with `sequences`, ids the structures') and `palette` (the
  scene's, with `scene`; Themes › Palette). The looks stay on their own provider (`session/looks.ts`: TODO, a level like
  these).

### Summary

`models.session.summary` (`session/summary.ts`): what is loaded, from the scene's roots and their facts; `undefined`
while nothing is. `title` (the one structure's label, else "N structures"; with none, the one root's label, else "N
items"), `structures`, `atoms` (`undefined` while a structure's count is pending), `volumes`, `others` (roots that are
not structures) and `text`, the line ("1CBS · 1,213 atoms", "2 structures · 4,523 atoms · 1 more"; the atoms left out
while pending). It follows the scene only while something listens (a read with none counts once): the facts are counted
when read (Scene › Facts), never because a plugin was made (the feature depends on `scene`); `subscribe` replays the
current value as a `State`'s does, `listen` tells changes only. Why the plugin's: Home's line (viewer › Home) and a
host's own panel read one value.

### Data

- **The language is built at the first save or open** (`languageOf`), from the transformers the composition lists (the
  built-in features' in `session/transformers.ts`; a feature's `session.transformers` and `session.kinds`), never from
  the engine's process-wide registry. A kind is the transformer's id: `ms-plugin.x` is `x`, `ns.x` is `ns:x`; its params
  are the definition's names (values `any`: the engine checks and completes them on build). A kind whose params are its
  input's is open (`SessionKind.open`: the names a saved cell has are not checked, as a kind no transformer makes): the
  engine's shape representation, the shape feature's (`shape-representation-3d`), its params its shape's, so a session's
  shapes (a kinemage's, the tunnels') draw again. Checked by repr's `defineLanguage`; no repr change.
- **Each cell is one node**, in the cells' order: kind, `id` the ref through the ref ↔ id map, params in the
  definitions' JSON spelling. The cell's state is the `cell:` namespace (`cell:hidden`, `collapsed`, `locked`, `ghost`,
  `hidden-parts`: the contents an eye hid, by their items, `tags`, `depends-on`). repr declares no param with a `:` and
  carries a foreign key unchecked, so the plugin checks it (`checkSession`), and that ids are unique across the `data`
  level (repr's are among siblings).
- **The ref ↔ id map**: a ref that is an id not starting with `r_` is its own id; any other is `r_` plus the ref with
  `_` and every character an id rejects as `_<hex>_`. A bijection with no table; an `r_` id that does not decode
  (another tool's) gets a new ref. Step keys use it too.
- **What JSON lacks**: an absent value is left out (opening completes it: a session round-trips by value, never bytes);
  a value reference is `{ ref }` (the engine binds `getValue` on build); an asset is `{ _asset: <id> }`; a record key
  `kind`, a reserved one or one starting with `_` gets one more `_`; a function is dropped
  (`struct.session.param-dropped`, an engine bug where it is a default). Raw data is always a held asset, deduplicated
  by its hash; inputs the engine marks not serializable (`read-file`, `import-string`, `import-json`) follow
  `config.session.unsavedInputs`.

### Runtime

The engine's tree is the truth for `data`: serialized at save, built at open (`setSnapshot`, new versions so every cell
is rebuilt). Between the two nothing is mirrored. The placeholders are a checkpoint level (`placeholders`): an undone
open takes them back.

### Opening

Every source through `session.open` (`file`, `data` or `url`: exactly one, `struct.session.source`; storage and server
are not here yet, `struct.session.unsupported`). Read: the bytes bounded (`checkRawSize`, an archive's MessagePack entry
too), sniffed (zip, MessagePack, text), JSON scanned before parsing (held JSON too); a v5 file translated. Then, before
anything changes: the tree's bounds, the step count, the version (a newer major `struct.session.newer`), the validation
(any error but an unknown kind: `struct.session.invalid`), the hosts of every location it reads (its URL assets and
plain-string `url` params) asked once (`fileScope`). **Its reads are the file's**: the build runs under
`runs.narrow(fileScope's answer)`, or `{ origin: 'file' }` with no location or no security part, so every cell it makes
reads as `file`. Applied in order: component options and interactivity, the look, behaviors
(`struct.session.unknown-behavior`), data, the story, the view. A node of a kind the composition lacks, one whose held
file is missing (`struct.session.missing-asset`) and a cell that fails to build (`struct.session.cell-failed`, removed
from the engine's tree) are placeholders with their subtrees, saved back unchanged; nothing made at all fails
(`struct.session.nothing-made`, naming the first cause). The engine's transaction reverts on any failed cell: the open
accepts its own failed cells, restoring the engine's error flag to what it was before (an enclosing group's failure
stays); a public "accept partial" option is an engine TODO. The report: `{ opened, cells, placeholders, issues }`.

### Archive

`.molsx`: a zip of `session.json` (or `session.msgpack`) and `assets/<id>`, binary and compressed files stored; `.molsj`
the tree alone (held files dropped, `struct.session.not-held`). Held bytes are written once: by their hash, the bytes
compared on a hit; a file read at save whose bytes another asset holds is a `copy` of it. A URL asset's request headers
and body are not saved (`config.session.keepRequestHeaders`, off: they carry secrets; `struct.session.request-dropped`).
`config.session.form` `auto`: an archive when a held file exists. Encoding JSON, MessagePack when a column passes
`config.session.inlineMaxBytes` (`auto`). An archive past `config.session.maxHeldBytes` fails naming its largest files
(`struct.session.too-large`). Read within the archive bounds, its central directory first.

### Snapshots

- **The list is the engine's** for now (its owner until the MolViewSpec runtime has a port): `plugin.models.snapshots`
  (`steps`, `current`, `playing`, `transitionPlaying`, `lastRemoved`; the current step's transition read only for a
  playback bar: `transitionTime`, `transitionDuration`, `transitionFrameMs` in ms, 0 without one, `transitionLoop`)
  reads it again after each engine update (`followEngineList`) and after each of its commands; an entry without a key
  gets `step-<n>`. A step's picture is read on demand (`image(key)`: its asset's file, none without one), never kept in
  a step's row.
- **A step** keeps its key, title, Markdown description, duration, picture, the levels it includes
  (`config.snapshot.include` on Add) and its content: a patch over the session's `data` level, or a full state past
  `config.session.fullRatio` of the base (`config.session.stepForm`); the rest of the engine's snapshot in its `engine`
  record; a transition's frames with their data as data levels. A patch whose base moved is stale
  (`struct.session.stale-step`, retake it). A step that keeps a camera keeps v5's camera transition (`cameraMs`: how
  long the camera eases into it, v5's `animate` and its duration, 250 ms by v5's default; 0 jumps, written `animate`
  over 0 ms: the engine's `instant` passes no duration and its camera reset eases 250 ms; a step without a duration, an
  older session's, shows that default): `snapshot.set-camera-transition { key, ms }` (0–10,000; a step without a camera:
  unchanged, said). Why: the person sets how a story moves between views (the author: "the camera eases from one to the
  next").
- **Commands** (`snapshot.*`, all `view`): list edits are saved, not undone; `set-key` renames `#key` and
  `apply-snapshot=` links in every description in the same edit; the last removal restores within
  `config.snapshot.restoreMs` (the plugin's: a headless plugin decides "too late"; a viewer writes its one restore time
  into it), and a new step's key is never the restorable removed one's (its restore would repeat it); a removal no
  longer restorable (a newer one, its time passed, read at the list's next change; `clear`; dispose) deletes its
  picture's asset, as the engine's remove would have; `clear` asks first. `apply`, `next`, `previous`, `play`, `stop`,
  `toggle-play`, `frame-back`, `frame-forward`, `seek` and `play-transition` are viewing and `safe`; playback's frames
  wait while the next step is still being shown (never two applied at once); `apply`, `next`, `previous`, `seek`,
  `frame-back` and `frame-forward` declare `replacesData` (plugin › Commands › Effects). A step's on-load commands are
  read through the link table, judged against the registered commands, run as `link` (a failure
  `struct.snapshot.on-load-failed`) and returned (`onLoad`); the engine's `tryExecute` never runs.
  `snapshot.follow-link` (`{ snapshotKey?, commands? }`, view, `replacesData`, not `safe`; its body a chunk of its own)
  follows a visual's link: its step, else its commands the same way (a failure `struct.snapshot.link-failed`).
- **A step's picture** (v5's `image`): `snapshot.add { image }` or `snapshot.set-image { key, image }`, a PNG data URL
  of at most 1,000,000 bytes (`struct.session.bad-thumbnail` otherwise; empty removes it), kept as the step's asset and
  saved with a session; `snapshots.image(key)` reads it. A retake drops it (the engine's replace). The plugin takes no
  picture itself: the view's is the viewer's (viewer › Snapshots), a headless caller gives its own.
- **Play on load** (v5's `playback.isPlaying`): `session.save { playOnLoad }` writes `play-on-load` on the story; a
  session that has it plays its story, from where it is, once `session.open` is done (two steps or more); a v5 state
  saved with its play on load translates to the same. Why: a file opened from a URL plays as the one it was made as.
- **A step's transition** (v5's frames, each a state of the data and the camera with its length):
  `snapshot.add-frame { key, durationMs? }` makes the scene as it is a frame (the first makes the transition),
  `snapshot.edit-transition { key, autoplay?, loop?, durations?, remove? }` sets autoplay and loop, each frame's length
  (one per frame) or removes a frame (`durations` each 1 to 600,000 ms; the last frame removed takes the transition
  away; a transition holds at most 100 frames, `add-frame` past it is `struct.snapshot.bad-frames`; a frame's state is
  the data without transient cells; `struct.snapshot.no-transition`, `struct.snapshot.bad-frames`);
  `snapshot.set-transition` stays the whole object's. `SnapshotStep.frames`, `autoplay` and `loop` read it.
- **The story's keys are its commands' own** (`shortcut`, scope `canvas`; plugin › Keys): ← → `previous`, `next`; Space
  `toggle-play` (what plays stops; else the story plays, or a one-step story's animation from its time); `,` `.`
  `frame-back`, `frame-forward` (the animation a `transitionFrameMs` back or forward through `seek`). A key with nothing
  to do (no animation, no story) is refused and goes on as a `key` event; the keys behavior's table changes them. Why
  command keys, not a key behavior of the feature's: a nearer scope's key behavior takes its keys before the keymap and
  is said to shadow it (B-5), and Help lists the keymap.
- **Playback and transitions step on the clock port** (`StructFeatureContext.clock`), never the host's timers: a step
  shows for its duration (else the list's delay), the list wraps as the engine's does; a transition shows the frame its
  time falls in, from `play-transition`'s `from` (at the end of one that does not loop, the start). **Every transition
  is the model's, whoever started it**: one that autoplays plays on the clock when its step shows (never the engine's
  timers) and keeps the story playing; one the engine started (a snapshot it applied outside `apply`: a document's load)
  is stopped and played on the clock from the start (`adoptEngineTransitions`); `autoplay` off (`setAutoplay`, a viewer
  under reduced motion) shows the step at the transition's start, waiting for its play; `seek` holds to the length and
  stops what plays (a scrub took over). The step being shown is a settle source; one that fails stops playback
  (`struct.snapshot.apply-failed`). Playback's steps are shown outside a command (no transaction, the redo list kept).
  Each reaction is one named function (`followEngineList`, `playbackTick`, `transitionTick`).

### Extensions

A feature's `session` (`FeatureSession`): `transformers`, `kinds`, `translate` (v5 translators by v5 id). The built-in
features' are read at creation; an extension's (eager, loaded or mounted) join while it is active
(`SessionContributions`), and the language is built again when they change. Opening checks the tree's bounds, its step
count and its version first (a refused session loads nothing), then reads its kinds: a kind a lazy stub declares
(`stub.session.kinds`) loads its owner before the tree is checked (EC-140); a v5 file's transformer ids that a stub
declares (`stub.session.v5`) load it before the file is translated, with its translators (EC-160). An owner that fails
to load leaves its nodes placeholders (its failure in the log); a kind with no owner is a placeholder
(`struct.session.unknown-kind`).

### MolViewSpec

Its loader fills the engine's list, which the story follows (plugin › Loading › MolViewSpec). A MolViewSpec held in a
session is read as the session's: its URLs through the policy with the open's narrowed origin.

### v5

`translateV5(file, { translators, transformers, commands, files })`: pure, never writes v5. The base entry (the current,
else the first) is `data`, the scene and the view; every entry of a list is a step (a patch over the base where small,
its animation in its `engine` record); the behavior tree's settings that differ from their defaults are `behaviors`
(behaviors this process lacks: `struct.session.v5.unknown-behavior`); `download` and `read-file` get `asResponse: false`
written. URL assets are read again; a `.molx`'s held files kept, a `.molj`'s missing
(`struct.session.v5.missing-asset`). Said once each: `struct.session.v5.unknown-transformer` (ids with counts, their
subtrees dropped), `.partial-camera`, `.unknown-link` (description links and on-load commands whose command is not
registered), `.dropped` (focus, selection bundles, host state, the device settings, look settings the viewer lacks, the
animation of a one-entry file).

## Presets

The `look` feature (`src/features/look/`): `plugin.models.presets`, the registry. A preset is data out: a pure
`build(facts, values)` returns `repr` nodes (components written as queries, with their representations), so it previews,
diffs and tests in Node with no engine. `StructureFacts` (`src/models/look-facts.ts`): counts, polymer gaps, entity
kinds, carbohydrates, polymer units, whether it is one model of a PDB entry (its id a PDB id), a confidence score
(ModelCIF's local metric values, a metric declared local, an AlphaFold DB `AF-` entry), the first model's experiment
(X-ray, NMR, a density map: the engine's reads of its methods) and source format (`sourceData.kind`: `CCD` a chemical
component), the longest entity sequence of each polymer kind (`polymerLengths`: protein, nucleic; a membrane is placed
around a protein chain of 15 residues or more), the first model's mmCIF categories (`categories`: an annotation the file
carries, NtC steps or partial charges, as an extension's `isApplicable` read it), the space group, the size class by the
configured thresholds; computed once per version of the structure's node. The catalog: `auto`, then the ported presets
(`empty`, `atomic-detail`, `polymer-cartoon`, `polymer-and-ligand`), then the engine's wrapped ones, then a
`Look.with({ presets })` host's and the composed features' `presets`; `config.presets.omit` leaves ids out. The minimal
spec composes `Look.with({ wrapped: false })` (the pure catalog only). The hierarchy presets (`default`, `all-models`,
`unit-cell`, `supercell`, `crystal-contacts`, `crystal-symmetry`) are a load's: a hierarchy id on a loaded structure is
`struct.preset.not-applicable`.

### Apply

- `structure.apply-preset({ target?, preset, params?, mode? })` is one undo step: a `group` joined by the run's own
  signal (the manager's, `options.signal`), composing `component.remove` for what the mode replaces, then writing the
  result. Why a group: a preset is a lane command composing others (plugin › Commands, Running from a host).
- Modes: `keep-mine` (`config.presets.applyMode`) replaces only the components a preset made: those tagged `preset:`,
  and those carrying the engine's preset mark (`structure-component-<key>`: a load's representation preset), so a load's
  look is replaced, never drawn twice. A preset's component holding the person's own representations (untagged) stays
  with them (EC-252): only its preset's representations go, and the new result's component of the same target is written
  into it. `replace` replaces all components; `add` adds beside, a same-named component labelled "(2)". A preset with
  `adds` always adds.
- Every node a preset makes carries `preset:<id>` and `preset-params:<hash>`; the structure carries `appliedPreset`
  (`struct:applied-preset:` tag: the id, the params as passed, a rule's `chosen`; read by `presets.applied(structure)`):
  kept in the tree, so undo and a session keep it.
- A component that resolves to nothing is dropped, as the engine's presets drop theirs; a representation type or a color
  theme not composed is skipped with `struct.preset.missing-type` or `struct.preset.missing-theme` (auto's quality theme
  without its extension). A preset whose `applies` refuses is `struct.preset.not-applicable` with its reason; a failure
  at any point (after the removal, partway through the write) leaves nothing changed (`struct.preset.failed`, or the
  failing code).
- **Ids** are letters, digits, `:`, `_` and `-` (an extension's `ext:<name>`): the command menu's Preset rows are
  `structure.apply-preset.<id>`, whose key takes no dot, so a dotted id is in the catalog but never in the menu. A
  renamed preset keeps its earlier ids as `aliases`: `presets.get` resolves them (a session's applied preset, a load
  naming one), never listed.
- **Offered** (`offered(facts)`, optional; `presets.offeredNow`): where the menu offers it, greyed elsewhere with its
  reason, while it still applies when asked (a load, a host's run): for a preset whose `after` judges each structure
  itself (an annotation's service keeping the look where it has nothing). Why apart from `applies`, which refuses: a
  load of several structures, one not covered, must not fail.
- **After its nodes** (`after(structure, values, run)`, optional): what a preset does past its nodes, in the same group,
  through `run` (commands by id, their results read to decide the next; a lazy extension's first run loads its part). A
  run that fails fails the apply, nothing changed (a group is all or nothing). Not in a dry run or a preview. Why: v5's
  annotation presets (Assembly Symmetry: the axes and the cluster coloring) do more than nodes, and a lazy extension's
  stub declares them as pure choices plus commands, with no engine code at the start.
- A dry run (pure presets) answers a `SceneDiff` in one form of id: `<structure>/<component label>` for what goes and
  what comes, and the structures changed.
- The step is labelled "Preset: <title>": a run may name its step (`StructCommandReturn.label`; plugin › Commands ›
  Runner), else the command's title.

### Auto

`auto` is a rule (`choose`), not a build: small, atomic detail with carbohydrate symbols; medium, polymer and ligand
when residues per polymer gap exceed `config.presets.auto.gapRatio` (always with no gap, as the engine's), else atomic
detail; large, polymer cartoon; huge and gigantic, coarse surface, or `auto-lod` for a mesoscale model. A choice not
composed falls back to polymer cartoon. A model with a confidence score is colored by
`config.presets.auto.qualityThemeName` when `qualityTheme` is on (and the theme is composed). `appliedPreset` records
`auto`, not its choice.

### Saved

A saved preset is a data preset (`SavedPresetData`: a title and components as queries with their representations' types
and themes), a `StructPreset` whose `build` instantiates them, in the Saved group. The person's are items of the
`presets` store (plugin › Persistence › Stores), read at creation; the app's are `config.presets.saved`.
`preset.save-current({ target, title })` writes the structure's components whose targets generalize (a keyword, `all`, a
MolScript query) and says what it did not keep (`struct.preset.not-kept`); `preset.remove-saved({ id })` forgets a
person's. Both are storage, not the document: effect `view`, never undone.

### Wrapped

Until ported, an engine preset (protein and nucleic, coarse surface, molecular surface, illustrative, automatic detail,
mesoscale) is a `StructPreset` with `wrapped: true` and no `build`: a static stub (id, title, group, description) with
no engine import. Its provider and registry entry load on first apply (`import()`) and are registered then (the engine's
`register`, taken out at disposal); why: the minimal bundle carries none of them. It applies for real inside the run
(the run's checkpoint is its undo); the components and representations it made under the structure are tagged as the
preset's afterwards. It has no preview and no dry run (`struct.preset.wrapped`); its params are the engine's. The ported
presets' extra representation types (line, carbohydrate) load the same way on first use, and so do the surfaces
(molecular, gaussian): `representation.set` and `.update` of a type register it first (`ensureLookNames`), so the Scene
inspector's type strip offers them before any preset ran.

### Menu

The `look-menu` feature (`features/look/menu.ts`, the default spec's): the Preset and Styles groups.

- **The quick rows first**: the preset rows and the quick style rows have `order: -1` (`@molstar/ui` commands §2.3), so
  Preset opens on the presets and Styles on the quick styles, the other rows (by target, from a file; color by, palette,
  layers) below. Why: those are what a person opens the group for; the rest is the advanced part.

- **A row per representation preset** (generated, `structure.apply-preset.<id>`, made again when the catalog or the
  saved presets change): its title, its group as the caption (Saved for a saved one), its glyph (`StructPreset.icon`, a
  name of the icon registry: monochrome as every command's; a saved one's `palette`, else `sparkles`; no colored
  thumbnail: at a row's size it told nothing), its description (and "Adds beside what is there", or "Applies on click,
  no preview" for a wrapped one). Greyed with its reason where it does not apply (EC-253). A run is
  `structure.apply-preset` (a `view` that queues it: one step, "Preset: <title>").
- **The mode** (keep mine, replace all, add) is the Preset group's shared argument, `keep-mine` by default; it is shown
  always (a group's shared argument is static), not only while the structure has the person's components.
- **The target**: the menu's values (`StructMenu.setValues`, `commands/menu-values.ts`): the viewer opens a family's
  group with its target (the picked structure) and gives it to the menu's model; the rows read it as their `defaults`;
  none, the current structures. Why the menu's: the scope is navigation, the app's; no view writes a plugin model, and a
  row without params runs at once and previews on its rest, so it takes no sentence.
- **The preview** (`preview.ts`, pure presets only, `config.presets.preview`, **off by default**: the author found the
  live preview confusing, so the menu is a plain command bar, a preset run on pick; the code stays behind the flag): on
  a row's rest the result is built (a dry run), its empty components dropped, and shown as a transient overlay: the
  result's representations made beside the state tree, all built before any is added to the canvas, the components the
  mode replaces hidden (each restored to its own visibility after); taken away when the highlight moves, the menu
  closes, a run starts, another preview comes, or the plugin goes; never a commit, no step. A representation that fails
  to build is disposed with what was made. Each part is built as applying builds it: a child of the structure (its
  `root` the structure's, so the root's properties, a cartoon's secondary structure, and the `auto` quality are the
  applied one's), the type's and the theme's properties attached as the state's representation transform attaches them.
  Why: a part made a structure of its own had no secondary structure, and every cartoon previewed as a coil's thin
  trace. Its ports (the canvas, how a representation is made, the time: the clock port's) are the engine's, a test's
  stand-in. The dry run and the draw together within `config.presets.previewBudgetMs` (200 ms), a type's first build not
  counted (its code, caches and pipelines, once per plugin: a small structure's first preview is not coarse for coming
  first): past it the preview is skipped with its reason, never drawn late, and the row's count says so next time (by
  preset, structure and version). Coarse only past `config.presets.previewCoarseAtoms` (20,000, the previewed
  structures' atoms together: under it a build at the applied quality takes milliseconds): a draw over the budget there
  is drawn once more coarse on a budget of its own (a few quality steps down: `higher`…`medium` to `low`, `low` to
  `lower`, never the lowest, a cartoon's flat trace; none where it applies one that low), and coarse at once next time
  ("3 components · coarse preview"); over it even coarse, "No preview: over 200 ms, even coarse"; under the gate, "No
  preview: over 200 ms"; a dry run alone over it, "No preview: its dry run over 200 ms". Why not
  `config.themes.preview.budgetMs`: that is a strip's slice per frame (4 ms), and a representation's build cannot be
  sliced. A change of the group's mode while a row rests draws its preview again in the new mode (one session: the
  browse's clear still takes it away). The count ("3 components") and the preview skip a structure past
  `config.preview.maxAtoms` and say so ("No preview: 1,234,567 atoms, over the 500,000 bound"): no dry run of a huge
  structure per hover. `models.lookMenu.preview` says what is previewed, or why not. The manager's preview port is
  `features/look/preview-port.ts`.

### Styles

- **Quick styles** (`structure.apply-style { style }`, one step; rows `structure.apply-style.<id>` with thumbnails,
  `thumbnails.ts`'s painter, a chunk loaded at the feature's init): `default` (lit; the engine's occlusion, shadow and
  outline: v5's Default), `illustrative` (light ignored, outline and occlusion on with v5's params unless on already,
  shadow off: v5's Illustrative), `stylized` (lit, outline and occlusion). Each is the look's `ignoreLight` (`look.set`
  with `reset: ['ignoreLight']`: a representation's own value goes too, v5's) and the canvas's effects (`canvas.set`) in
  one group; unchanged only while nothing differs and no representation has its own light. A preset row applies the
  style applied last again after it, as v5's quick styles.
- **Wiggle** (`representation.wiggle { target?, mode, scale? }`, one step; v5's Procedural Animation), on the target's
  structures only (each its own layer, the old wiggle layers removed from those structures alone): `dynamics` sets the
  look's animation (speed 7, amplitude 1, frequency 0.2) and removes the wiggle layers; `uncertainty` sets the
  amplitudes to 0 and adds a wiggle layer `{ uncertainty: scale }` per structure, compiled as v5's
  (`features/look/wiggle.ts`): an atom's B-factor, a coarse sphere's RMSF, normalised on the structure's own range, in
  256 levels, an entry per level over the target's atoms (the compile's `LayerValueEntries`, registered by the look
  menu: without it such a layer compiles to nothing); `clear` sets the amplitudes to 0 and removes the wiggle layers. A
  structure with no spread gets none, and the message says so.
- **Every theme** (`look.load-themes`, read): the engine's other color themes registered (plugin › Themes › On demand)
  and the catalog read again (`themes.refresh()`), so a picker lists v5's whole list.

## Themes

`plugin.models.themes` (`src/features/look/themes.ts`): the engine's color theme registry through one shape
(`ThemeInfo`: name, label, category, params, applies, legend, description, needs). The look registers chain, entity,
element and uniform beside what the representations bring; residue name, sequence, secondary structure and uncertainty
load on first use (`lazy.ts`), listed before by name, label and category (applying, previewing or listing annotations
loads them). A late part reads the state as it is and a picker lists the catalog, never only what has loaded
(§late-parts-read-now, ui dom §7): see Catalog.

- **Applies** per structure, by the provider's `isApplicable` (a lazy extension's theme before it loads: its stub's
  `applies`, so the pickers offer it): `all`, `{ some: n }` or `none`. `choices(target)` is a form's list (a choice's
  own `when`): every-structure themes first, then some-structure ones (hidden when `config.themes.someApplicable` is
  `hidden`), none-structure ones absent. ui's params form has no per-choice `when` yet: the list is the model's.
- `representation.color-by({ target, theme, params? })`: the target's representations (a node's, the components of the
  same normalized target, or every one for `all`) recolored in one edit, where the theme applies; what it skipped is in
  the message (EC-310); none applying is `struct.theme.not-applicable` (`data.field: 'theme'`). A representation that
  failed in the commit (a theme's property fetch that rejected: PDBe's report, 503) fails the run with
  `struct.properties.failed` and the cell's error text, the previous theme put back (`commitChecked`, below).
- **Annotations** (F-ANNOT-1): `annotation.list({ structure })` lists the themes of `config.themes.annotations` that
  apply; `annotation.apply` colors the structure by one.

### On demand

`ensureLookNames(config, { representations, colorThemes, sizeThemes, volumeColorThemes })` (`features/look/index.ts`):
the names a document uses, registered through the look's registry before a loader builds what names them
(`LookRegistry.names`, resolved in `names.ts`, a chunk of its own): a lazy representation or theme, else one of the
engine's other color themes over a structure, size themes or color themes over a volume (`engine-themes.ts`; their
labels the catalog's, `choices.ts`), or a lazy extension's theme (its stub's `themes`: listed in the catalog, the
extension loaded), each once, taken out at disposal. Each name on its own: an unknown one, or one whose chunk failed, is
returned missing and left to the engine's default, the others still register. Why: one path for every loader
(MolViewSpec's names, a session's), never a loader's own registrations.

### Catalog

Every representation type, color theme and size theme a form may offer, registered or not (`features/look/choices.ts`):
the lazy types (`LazyRepresentations`: v5's registry beyond cartoon, ball and stick, spacefill — backbone, blob surface,
carbohydrate, ellipsoid, gaussian surface and volume, label, line, molecular surface, orientation, plane, point,
polyhedron, putty; each v5's entry, a test holds them to v5's `DefaultStructureRepresentations`), the lazy and engine
color themes (`LazyThemes`, `EngineColorThemeNames`), a lazy extension's themes, the uncertainty size theme; each by the
provider's own label and category, kept beside its loader so listing loads no theme (`choices.ts`, a chunk of its own
loaded at the first form's read; a test holds them to the providers'). `scene.read-node` of a structure representation
lists them in its `type`, `colorTheme` and `sizeTheme` (`lookCatalogDefinition`: appended, their case an empty group
until loaded, the current choice always listed though it no longer applies) and names them in `pending`;
`representation.update` registers a pick (`ensureLookNames`) before its option is looked up (against
`currentDefinition`, as `scene.read-node` builds on: a cell's kept definition dates from its last update), a whole
choice taking its case's defaults under the params it carries. **Only where it applies**: an unloaded entry is listed
only when a cheap read of the drawn data says its provider's `isApplicable` holds (`RepresentationApplies`,
`ThemeApplies`, `SizeThemeApplies`: a polymer, carbohydrates, anisotropic B, B-factors, occupancy, formal or partial
charges, several frames; a lazy extension's theme by its stub's `applies`, model-archive's by its ModelCIF metrics; a
test holds each to its provider on the fixtures). A pick no cheap read ruled out that does not apply is refused in words
("Carbohydrate Symbol doesn't apply to this structure"), one whose chunk failed says it could not load
(`struct.representation.bad-value`). Why: a form built from the engine's definition listed only what was registered
then, so v5's types and most themes were never offered (§late-parts-read-now); offering what does not apply
("none-structure ones absent") made a pick fail and vanish.

### Look

The look's defaults (F-LOOK-1: hydrogens, quality, ignore light, material, solid surface, interior, animation, clip,
interactions) are the engine's component options, so the engine's presets read them too. `look.set({ values, reset? })`
changes them (checked against their params, `struct.look.bad-value`): a representation on the old default follows, one
with its own value keeps it, unless `reset` names the key (its own value goes too). An override is read from the
representation's params (`looks.overrides(ref)`, F-LOOK-2), never stored apart. The options are a checkpoint level
(`look`): undo restores them. `look.reset` returns to the options at creation; `look.get` reads them.

### Layers

- A style layer (`color`, `transparency`, `emissive`, `substance`, `clipping`, `wiggle`: v5's per-group wiggle, 0 to 1
  or `{ uncertainty }`; no size: the engine has none) is a target (a query, never atoms: a bundle is written as one,
  below), a value and an optional component scope. A live target is read when the layer is made and kept as its
  expression; the live selection ("Color [selection] [red]", the Selection panel's and bar's sentence): each structure
  holds its own part, never another's (its address when it reads back, else its atoms as that structure's expression;
  EC-274 colors), one layer per structure, one step; an empty selection is `struct.selection.empty`. The conversion is
  the selection model's (`layerTarget`), so the minimal plugin, which has no selection, never carries it. Exact atoms (a
  bundle: a pick's, `scene.pick`, the atom menu's target) are written the same way, each structure's atoms as its own
  element-level expression (the target reader's `asQuery`, one place for every layer and `representation.hide`); a
  bundle never reaches a layer. A structure's layers are kept in order on its cell (`struct:layers:` tag): undo, a
  checkpoint and a session restore them with the tree. `types` (v5's "representations") keeps a layer to representations
  of those types (sorted, once each; none or empty: every type), part of its place. `looks.layers(structure)` lists them
  with their ref (`<structure>/looks/<id>`) and whether the target matches anything (EC-313: one that matches nothing
  stays, marked) and where it is (`where`: its atoms as an address of a few ranges, else their count; read when asked;
  the address is the selection model's `addressOf`: without the selection, the count).
- `representation.color({ target, color })` is a color layer. A layer of the same place (normalized target, scope, kind)
  replaces the old one's value (`config.themes.layers.samePlace`); within a kind later layers win, kinds stack; `clear`
  removes earlier layers of its kind. `add-layer`, `update-layer` (coalesced), `move-layer`, `remove-layer`,
  `clear-layers`: one step each. Its message names what was styled: the live selection by its words (Selection › Words:
  "Colored ILE 10 A (8 atoms)", "Added transparency to A 10–12 · 3 residues", "Colored SER 12 A · 2 atoms"; beside other
  kinds its atoms' count, in atoms when one atom or picked at the element level), another target by its structures
  ("Colored 1 structure"). Why: the status says what the person changed, not where it is kept.
- Compiled into the engine's layer cells from bundles, one per representation and kind (tagged `struct:layer-cell`;
  another writer's cells are left alone), each target resolved on the structure's root; only what differs is written.
- **Re-resolution** (`layerReresolution`, a reaction a behavior will own): at the end of every lane run (a commit or a
  group), inside its transaction and step (the runner's `runs.finish`), the structures whose object, representations or
  layers moved since their last compile are compiled again; so a switch or a representation added gets its layers in the
  same undo step. Compiling what is compiled writes nothing; nothing compiles outside a run.
- Past `config.themes.layers.maxPerStructure` layers: `struct.layer.many`, a warning, never a refusal.

### Palette

The scene's palette is a checkpoint level (`palette`), a saved session's `palette` level (with `scene`; a value that is
no palette opens as the legacy one): `default` (the `many-distinct` list), `standard` (each theme's own, the earlier
Mol\* one), `colorblind` (Okabe-Ito), or a list of colors. `representation.set-palette` is one commit re-coloring every
categorical theme (a theme whose params have the engine's `palette` choice); a preset's and `color-by`'s categorical
themes draw from it. A new (or cleared) scene starts with `config.themes.palette.default`; a session with its scene and
no palette (v5's, an older save) opens with `config.themes.palette.legacy` (`standard`, EC-316); one saved without
`scene` leaves the palette as it is. Why: its themes' colors were made without the scene's palette; a session without a
scene says nothing of it.

### Legends

`lookMenu.legends` (the `look-menu` feature's, `features/look/legends.ts`): one legend per color theme and params the
visible representations are colored by (a node and its scene ancestors shown), in the order first met, with the
structures and the representations it is used on; uniform has none, nor a legend with no entries. Computed on read,
again after the engine's data changed. Why the plugin's: the theme's legend needs its provider and the structure: the
plugin gives colors, the view draws.

**Only what is drawn, one source** (`features/look/drawn.ts`, installed by the `look-menu` feature as the themes'
`setLegendCut`: the minimal spec carries none and gives the theme's table as it is; why: the minimal bundle's bound):
`ThemeInfo.legend(target, params)` is a legend's only source, read by the corner (`lookMenu.legends`, with `drawn`: its
representations) and by every theme help (the inspector's, with `drawn`: its representation; Color by's, the structure).
Without `params`, the theme as color-by applies it: the scene's palette (`withPalette`), so a swatch or a help reads the
colors a click gives. `ThemeTarget.drawn` names the nodes whose data is drawn (a representation's source structure, a
component's); without it, or while none of them has data yet (not built), the target's structures. A table by element
(`element-symbol`) lists the elements of that data (once per structure), the common ones first (C, N, O, S, P, H), then
the table's order; a table by chain (`chain-id`) its chains, keyed as the theme keys them (`auth` or `label`; an entry
naming several, a palette wrapped, keeps those drawn); other tables and gradients as the theme gives them. Why one
source: a cut made where one view aggregated (the corner) was missed by the next view that read the theme (the help
listed the periodic table again); a legend says what is drawn, never the periodic table. A table's entries are in the
theme's words (`entryWords`, after the cut to what is drawn, by the table's keys): a key of the theme's color map params
(secondary structure's `alphaHelix`, molecule type's `water`) reads as its param's label, else as every form names it
(ui's `nameToLabel`: "Alpha helix", "3-10 helix", "DNA"); a camelCase key or the theme's own name as its entry
(uniform's) in words ("Uniform"); an entity key (`<id>|<serial>`, entity id's and illustrative's) as its entity ("Entity
1", "Entity 1 (2)" for a later source); keys in capitals (elements, residues) and other keys stay. Why: a legend speaks
as the form that edits those colors, and never shows a raw name; a lower case key alone stays (a chain's id may be one).

**A representation's legend** (`representation.set-legend { ref, show? }`, toggled without `show`): its legend shown or
hidden on the canvas; effect `view` (no undo step), held in `lookMenu.hiddenLegends` for the plugin's life, never saved,
never pruned: a removed representation's entry stays, so an undone Remove brings it back with its legend hidden (a ref
never names another node, and the set holds only what the person hid). A hidden representation adds nothing to
`lookMenu.legends` (its theme's legend over the others' data, or none). Why a view setting, not the scene's: what the
canvas shows beside the picture, like `view.legends` (all of them, the viewer's) and `sequence.set-legend`.

### Previews

`themes.preview(structure, theme)`: the colors a theme gives at most `config.themes.preview.maxElements` elements of the
structure, one every `elementCount / maxElements` in unit order (no index of the elements built), computed headless off
the frame: past `config.themes.preview.budgetMs` it yields before going on. Cached by the node's version, the theme, its
params' hash and the palette (`config.themes.preview.cacheSize`, least recent dropped). A theme that attaches custom
properties, or a structure past `config.preview.maxAtoms`, gives a placeholder, never fetching for a preview (EC-312).
`choices(target)` and `applies` take the structures a `ThemeTarget`'s own `target` touches when it names one.

## Markdown

`readLink(href, { commands, linkCommands, focusRadius })` (`src/features/snapshots/links.ts`, no DOM): `#key` a step,
`https:` a page, `!k=v&…` (URI-decoded; a part encoded whole, `k%3Dv`, decoded before its split, as the engine reads it;
a malformed escape `unknown`) an engine action through the link table, each event (`click`, `enter`, `leave`) its
commands: `apply-snapshot`, `next-snapshot`, `play-snapshots`, `stop-animation`, `play-transition`, `center-camera`,
`focus-refs`, `highlight-refs` (channel `link`), `query` (highlight on enter by default, focus on click with
`action=focus`, radius 3 Å), the audio actions, `cmd=<id>&<param>=<text>` (enter and leave only for `highlight.*`). A
command not flagged `safe`, or not registered, makes the link `blocked` with its reason (plugin › Commands › Links); a
key with no row is `unknown`. Refs are scene node ids (resolvers for `mvs-ref:` tags: a TODO).

## Security

### Origins

- Every read has an origin: `person` (a gesture), `host` (the host's code), `url` (URL parameters), `file` (a location
  inside an opened file), `link` (a command link). `script` reads as `person`. A read with no scope (an engine behavior
  fetching on its own) is `file`, the strictest. Why: a file's locations are judged as the file's, never as the
  opener's.
- **A run's origin travels with the run, not the lane.** The link guard judges the run's own origin (`options.origin`,
  its fourth argument). A nested run inherits it from the run it is part of: a group's bound `run` (ui), a group's own
  origin at `groupHooks.begin` (else a person's), a run given another run's signal (the runner finds that run by the
  manager's `callerSignal`), unless it names its own. Engine reads during a lane run take that lane run's scope
  (`runner.scope()`: only lane runs write the engine). Every run's command gets `ctx.assets`, the policy-checking
  manager bound to the run's own scope (`forScope`): a `view` or `read` run beside the lane is judged as itself, never
  as the lane, and never as the strictest `file` when it has its own origin. A read with no run at all is `file`. Why: a
  link's read must never borrow a person's lane, nor a person's run a link's.
- **One sweep over every path** (`src/_test/origins.test.ts`): a load, a file's locations, an archive's entries, a
  behavior's state trigger, streaming, a link's commands and a lazy part's replayed call, each caused by a person (read)
  and by an origin that may not read the location (refused), a file's reads refused whoever opened it. A part that adds
  a read path or a reaction adds its row. Why: the same class of bug (a reaction or a path judged as the lane's,
  `host`'s or the last run's) was found one lane at a time; a row a path, not a finding.
- **The policy is outermost and built in**: the security feature's seam (`readPolicy`) wraps every other built-in's,
  whatever the spec's order; a seam listed after it fails `struct.compose.assets-outside-policy`, and the feature as an
  extension or a lazy part fails `struct.compose.policy-not-built-in` (it would read unjudged until it loads).

### Policy

- **Over core's policy, never a copy**: schemes, relative locations under a base, `file:` under a root and credentials
  in a location are `@molstar/core/util/assets-policy`'s `checkLocation`; the plugin adds origins, hosts (`'any'` or a
  list), the private network, a file's unknown hosts, `data:` (bounded by `dataUrlMaxBytes`, measured before decoding)
  and `blob:` (only the plugin's own).
- **Judged as read**: the location's scheme, whether it is relative, and the `data:` and `blob:` branches come from
  core's result (`checkLocation`'s `url` and `relative`), never from the raw string: the parser drops controls and tabs
  (`"\u0001https://…"`, `"ht\ttps://…"`, `"da\nta:…"` are what they read as). Why: a check on other text than the one
  read is no check.
- **The private network** (localhost, a single-label name, `*.localhost`, `*.local`, `*.internal`, `*.home.arpa`,
  `*.lan`, a trailing dot dropped, loopback, link-local, RFC 1918, shared, benchmarking, multicast and reserved IPv4,
  unique-local IPv6, and IPv4 inside IPv6: mapped, NAT64, 6to4) is refused where the origin's policy says, unless the
  host is listed, and before any prompt: a file's opener is never asked to allow a private address. A relative location
  is the page's own and is not judged as a host.
- **The manager**: `policyAssetManager(inner, policy, { scope, onRefused })` wraps the `assets` port's manager;
  `resolve` of a URL is judged before the inner manager is asked, and the inner manager is told the grant's credentials,
  redirect rule and `maxBytes` (the stricter of the caller's and the grant's); a read past `timeoutMs` rejects (core's
  `bounded`) or past `maxBytes` is `struct.security.bound-exceeded` saying the bound ("larger than the 50 MB this viewer
  reads"); the engine reverts the node of a failed read and its reason with it, so `refusalOf(location)` keeps the
  latest bound's refusal and the load that asked fails with it, not with "nothing was read". Files the person picked
  pass. `check(location, origin)` answers without reading, so a view disables an action before a press
  (`plugin.models.readPolicy`, the security feature's: an extension's row disables its fetch with the reason).
- **A held asset** is judged by the origin of each read, and served with the net options it was first read with (the
  inner manager refuses held bytes to a read with other credentials or redirect rule): a cell the person loaded re-runs
  with no scope.
- **No body or headers** from `url`, `file` and `link` origins (or none): a file must not make its opener POST or send a
  header. Refused, `location-refused`.
- **The engine's own `fetch`** (a density server's header, the EMDB and PDBe APIs, a state's snapshot) is answered by
  the policy-checking manager (`routeEngineFetch`, by the security feature's `init`, per plugin; its disposal puts the
  engine's own back only while the routed one is still there). Why: the engine never fetches unjudged.
- **Bound reads** (`bindScope(prefix, scope)`): the engine's reads under a prefix judged as a scope bound to them (a
  density stream's, by the origin that set it up), the latest binding winning, before the running command's scope; a
  run's own view (`forScope`) is never bound.
- **The inner manager's errors** are rethrown with their locations redacted (`redactText`), the original as `cause`.
- **Redirects**: a redirect is a new read. A manager that follows by itself cannot re-judge a hop, so the grant says
  `follow` only where no hop could reach what the policy refuses (any host, private network allowed); elsewhere `error`,
  and a network port that follows hop by hop judges each with `checkRedirect`.
- **A refusal is an issue on its source**: inside a read it rejects with `SecurityRefusal` (its `code`, `reason`, and
  the location whole in `detail`); the load that started the read reports it and the rest of the file loads.
- The plugin's own readers (Seq\*'s `AssetReader`, archives) are `policyReader(manager, scope)`: core's reader shape on
  the same manager. Relative locations are not read through it.

### Defaults

Each is `config.security.<host>`, one policy per origin. The browser's two (the app's and an embedding's) allow by
default; the options are for who wants less (below):

|                                 | app                                                 | embedded                                      | Node                                                   | tests                                  |
| ------------------------------- | --------------------------------------------------- | --------------------------------------------- | ------------------------------------------------------ | -------------------------------------- |
| schemes                         | `https:`, `blob:`, `data:`, relative under the page | the same                                      | `file:` under the root; `https:` when hosts are listed | `https:`, `fixture:`, `blob:`, `data:` |
| hosts for `person`, `host`      | any                                                 | any                                           | listed                                                 | those a test names                     |
| hosts for `url`, `file`, `link` | any                                                 | any; an embedding's list (`hosts`, or `page`) | listed                                                 | those a test names                     |
| private network                 | refused for `url`, `file`, `link`                   | the same                                      | refused unless listed                                  | as the app                             |
| credentials                     | `omit`                                              | `omit`                                        | `omit`                                                 | `omit`                                 |
| redirects                       | `follow` (see Policy)                               | `follow`                                      | `error`                                                | `error`                                |
| unknown hosts of a file         | `ask` (with a list)                                 | `refuse` (with a list)                        | `refuse`                                               | `refuse`                               |
| one read                        | 1 GB, 600 s                                         | 512 MB, 300 s                                 | 1 GB, 600 s                                            | 1 GB, 600 s                            |

The app says `app` (`apps/struct-viewer`'s spec); the config's default is `embedded` in a page and `node` outside one
(no `document`), and an embedding given no list or page outside a page keeps none for `url`, `file` and `link`. Tests
read through the fixture adapter, which never reaches the network: `fixture:` locations read (a location with no host is
not judged as one), a public host only when a test names it, redirects refused. Why any public host in the browser, for
every origin: reading public data without credentials is what a viewer is for, and a file naming a public host can do no
more than the person could; the harm is reaching what only the opener can, so the private network stays refused for what
a file, a URL parameter or a link names (a page's reads into the person's own network). A host is judged by its name
only: a DNS name is never resolved, so a public name pointing into the private network is not caught (the browser's own
private-network rules are the guard there). Why Node lists hosts: a server fetching what a file names is server-side
request forgery.

### Options

Who wants less sets them, one policy per origin under `config.security.<host>` (`StructSecurityPolicy`): `hosts` (a
list, or `'any'`), `unknownHosts` (`'refuse'`, `'ask'`: the file's prompt, Allow once; `'allow'`), `privateNetwork`
(`'refuse'`, `'allow'`), `credentials`, `redirect`, `maxBytes` and `timeoutMs`; besides them `base`, `root`,
`dataUrlMaxBytes`, `bounds` and `linkCommands`. `embeddedSecurityDefaults({ hosts })` (or `{ page }`, the page's own
host) is an embedding's list for `url`, `file` and `link` origins. A refusal names the option that would allow it, at
the defaults in force ("… is not allowed (allowed by listing www.ebi.ac.uk in config.security.embedded.file.hosts, or
config.security.embedded.file.hosts: 'any', or config.security.embedded.file.unknownHosts: 'allow')"). Why: a person who
sees a refusal is told where to change it, without reading the code.

### Files

- An opened file reads as origin `file`. Its hosts outside the list are asked once for the whole file, before anything
  changes (`fileScope`): the `HostsPromptModel` holds a pending request (each host and what it serves, "rcsb.org: 2
  structures") that a host answers, Allow once (those hosts for this open's scope) or Cancel (nothing opens,
  `host-unconfirmed`); requests wait in order, the open's signal and disposal cancel. Headless and embedded refuse per
  read instead.
- No file loads code, and nothing reachable from a file sends or stores (links run only safe commands).

### Bounds

- Everything a file sizes is bounded (`config.security.bounds`, `DefaultSecurityBounds`): a session 256 MB decoded, a v5
  session's JSON 256 MB, depth 512 (queries 64), 2,000,000 nodes, 1 MB a string, 10,000 snapshots, 100 issues a node and
  the first 10 places a code, archives 1,000 entries, 256 MB together (a session's: `config.session .maxHeldBytes`), 64
  MB an entry (a data file's 1 GB), ratio 200 above 64 KB, names of 256. A session's raw bytes (`checkRawSize`) are
  checked before decoding. A URL's read is bounded by the read policy's `maxBytes` for its origin (1 GB a person's, as
  `dataFileBytes`), in the asset manager every read goes through (a body past it stops there,
  `struct.security.bound-exceeded`): `data.download` and every load's URL need no bound of their own; `dataFileBytes`
  bounds what is handed in (a file, data, base64), which the manager never reads.
- Refused before allocating, `struct.security.bound-exceeded` naming what, the bound and the size; a size equal to the
  bound passes. A JSON text is scanned (size, depth, strings) before it is parsed; a decoded tree is walked without
  recursion; an archive's central directory is read before any entry is inflated (core's `readArchiveListing`).

### Text

- Text from data is plain text: C0 controls but tab and newline, DEL, C1 controls, the bidi embeddings, overrides and
  isolates are stripped; a label is cut at `labelMaxChars` code points with `…`, the full text kept for the hover; text
  that reads as a sentence is quoted (`quoteText`). Nothing here builds markup: the views draw it as text nodes.

### Redaction

- A location in a message, an issue or the log is written without credentials, query and fragment
  (`https://host/path?…`), a `data:` or `blob:` location as its scheme; the whole location stays in the issue's detail,
  for the host, never in a toast or a session. `redactText` does it for every location inside a message. Why: a URL's
  query carries tokens.

## Persistence

A preference (theme, layout, keys, settings that differ from defaults) is kept per browser through the storage port; the
document (the scene, its looks, cameras, snapshots) is the session's. A preference is never written into a session, and
opening a session never changes a preference.

### Stores

| Store      | What                                                                                    | Budget (`config.persist.*`) |
| ---------- | --------------------------------------------------------------------------------------- | --------------------------- |
| `settings` | the settings areas' differences from their defaults, by area                            | 64 KB                       |
| `keymap`   | nothing the plugin keeps: the keys are `settings`' (`behaviors.core.behavior.keys`)     | 16 KB                       |
| `layout`   | the `layout` area                                                                       | 16 KB                       |
| `presets`  | saved looks, by id under an index                                                       | 100 items, 2 MB             |
| `sessions` | sessions kept in the browser, by id under an index (`sessions.enabled`, off by default) | 20 items, 500 MB            |
| `restore`  | the light restore, replaced                                                             | 10 MB                       |

- A value carries its version and time. A reader migrates a known older version (`migrations[store][from]`), items too,
  and drops a newer or unknown one, or one whose migration throws, with one info line (`struct.storage.dropped`), the
  defaults used; a read never rejects for it.
- Preferences are written debounced (`config.persist.debounceMs`, 500), only what differs from the defaults. Dispose
  writes what is pending, then frees the key; a preference written after it is dropped. Why: its timer would write after
  the key was free, over the plugin made again under it.
- **A save holds no value half dragged**: `session.save`, `session.keep-light` and `snapshot.add` `awaitsEdits` (ui
  commands §4.8): they wait for the open transactions to end before they queue, then read the engine's tree. Why before
  the lane: a transaction's last send queued behind the save would wait for it.
- An item store's items are found by their keys, so two tabs saving at once keep both; its index (sizes and times,
  re-read and merged on each write) spares reading the items, an item it lacks is sized from itself.

### Failures

- A storage that throws turns the stores to memory for the rest of the visit, said once (`struct.storage.unavailable`, a
  warning); every preference command still succeeds. A preference past its budget is not kept, with one warning. Only a
  write whose purpose is to store fails: `writeItem` with `struct.storage.full` (what is taken, the budget, the hint:
  download instead, or forget something in Storage) or `struct.storage.unavailable`; nothing half-written remains.
- The light restore past its budget is not kept, said once, and the previous one removed: a stale scene never comes
  back.
- Every write and `clear` go through one queue: a clear waits for the save before it. Disposal writes what is pending,
  then frees the persist key.

### Privacy

- `storage.list` (read), `storage.forget({ store, id? })` and `storage.clear({ confirm })`: all through the port, all
  headless, never undone (effect `view`). Whether a store that keeps between visits is composed is
  `models.settings.keeps`, never read from a message. Only Forget everything asks: without `confirm` its check refuses
  it (`invalid`, `field: 'confirm'`); forgetting a preference store by `id` is refused the same way (`field: 'id'`). An
  empty `id` is no id: the whole store. Forgetting `settings`, `keymap` or `layout` resets the running values of their
  areas: what is shown is what is kept.
- `settings.get({ area? })` and `settings.set({ area, values })`: preferences only, never an undo step and never safe. A
  patch is checked deeply by its area's params (`@molstar/ui`'s `checkArgs`: unknown names fail with the allowed keys,
  values out of range with the range); "already so" is `changed: false` and keeps nothing. A kept area that no longer
  fits its params is dropped with one line (`struct.settings.dropped`).

## Extensions

The extension host (`src/extensions/`): an extension is a feature from another package (plugin › Composition), eager or
lazy, composed at creation or mounted at run time. `plugin.extensions` lists each (`ExtensionInfo`: id, title, `lazy`,
`mounted`, `state` `stub` | `loading` | `loaded` | `failed`, the last failure), loads a lazy one (`load(id)`, what first
use and Retry run; never throws: `{ ok }` or `{ ok: false, code, message }`, `code` a catalog code; an id unknown:
`struct.extension.unknown`) and mounts one (`mount`). Built features reach it through `StructFeatureContext.extensions`
(a lazy owner's `load`, the session part: none until the host loads). The host's code is its own chunk: loaded at
creation only when the composition has a lazy part or an eager extension with a hook or a session part, else at the
first `mount`. Why: a composition without extensions carries only the stub check and the facade.

- _*An extension package's Struct* parts are entries of their own_* (`./struct-plugin`, `./struct-viewer`, their
  `src/struct/` modules), never imported by its v5 modules: the v5 viewer composes an extension through its v5 entries
  (`behavior`, `ui`), so it never loads Struct*, `@molstar/ui` or the extension's panel. `biome.json` checks both ways:
  a Struct* part imports only core, model, the Struct* plugin and viewer and ui (per extension), and an extension's v5
  modules none of these nor its own Struct* parts (all extensions). Why: the author (2026-12-02), "make sure this stays
  separately importable so that the V5 viewer composition doesn't import these".
- **An extension's context is the narrow one** (`StructExtensionContext`): no engine, no guards; `checkpoint.add` only
  (a level of what its commands keep, so a step's Undo and a failed group put it back; its removal on the part's `init`
  disposal); its `commands` the manager's `run`, `group` and `registered` by id, so a lane command of its own composes
  others in a `group` as a feature's does (Commands, Runner); its behaviors' owner is its id. A lazy built-in (a stub in
  `features`) gets the built-in's context when it loads.
- **What is applied at run time** (a lazy load, a mount): `engine`, `engineHook`, `models` (`models.ext[id]`),
  `commands` (its overrides applied), its menu part (`groups`, `menu`), `init`, `behaviors` (their overrides applied),
  `formats`, `session`. `settings`, `labels`, `presets` and `loadActions` are read once at creation: an extension
  bringing them later is told so once (`struct.extension.not-applied`, a warning) and they are left out. The rule (slice
  2): a lazy extension declares its settings area and label sources in its stub, or the composition refuses those parts
  on it. A read seam (`assets`, `readPolicy`) is a built-in's only: `struct.compose.policy-not-built-in`.
- **All or nothing** (EC-220): an activation checks first, then runs in that order; a throw anywhere undoes what it did,
  in reverse (`init`'s disposal, then every behavior it owns, those `init` registered before a throw too, the menu part,
  the commands, the models, the hook and the registrar), and fails `struct.extension.failed`
  (`"<id>" could not load: <message>`); a coded composition error passes as it is. A removal (disposal, unmount) runs
  the same undo.

### Trust

- **Extensions are trusted; files are not.** An extension (eager, lazy or mounted) is code the host composed: it runs in
  the page as the person, with the person's reach (its commands, its views in the viewer's places, its engine hook).
  There is no sandbox: the narrow context keeps extensions off the plugin's insides, not off the page. What is judged is
  what comes in as data (a file, a URL, a session, a link: plugin › Security), never a composed part. Why: an extension
  is chosen by the host like any dependency; isolating it would cost every place a message boundary for no gain against
  code the host already runs. A host that loads extensions it does not trust is outside this model.

### Engine hook

- **`engine` and `engineHook` are an extension's only routes to the engine.** `engine` (registry entries, dynamic
  behaviors, config items) is composed into the engine spec at creation (plugin › Engine); a lazy or mounted one's goes
  through the registrar when it activates. `engineHook({ engine, registrar, models })` runs once, at creation (an eager
  extension, before the features' `init`) or when it loads or mounts; it may be async and may return its own undo.
- **The registrar** (`EngineRegistrar`, `engineRegistration`): `registryEntry` (the engine's `register`: checked against
  what is registered, a conflict throws and changes nothing; undone exactly), `behavior` (a cell of the behavior tree in
  its category; a cell that fails fails the activation; deleted when it goes), `config` (a stack per item and engine
  over the value before the first: one extension's undo leaves a later one's value, the last puts back the earlier
  value), `add(undo)`. Everything is undone in reverse when the extension goes; twice is once. Why: the list of
  extensions with a hook is the list of what must move when the engine is replaced, and nothing an extension did
  outlives it.
- A MolViewSpec runtime extension has no registrar method yet (the runtime has no registry of its own): TODO.

### Lazy

- **A stub composes** (F-COMPOSE-5): `LazyStructExtension.stub` declares its commands (id, title, category, group,
  shortcut, scope, and optionally `params`, their shape, and `effect`), behaviors (id, label), formats, generated
  prefixes, menu prefixes, sequence tracks (id, label, `auto`), its command `areas`, its color `themes` (name, label,
  category), its `presets` (pure choices), its label lines (`labels`: id, priority, group), its target `keywords` and
  `session` (`kinds`, the `v5` transformer ids it translates). The themes are in the catalog from creation and a theme
  of these named (a preset's, a pick, a document's) loads the part first (Themes › On demand); the presets, keywords and
  labels are composed at creation (a label's line is the loaded part's, none before; a preset's `after` runs the part's
  commands, so applying it loads the part: Presets › Apply). Why: what the start must offer (a model colored by its
  confidence on load, v5's presets and queries) without the part's code. Its commands are registered as proxies (an
  override's `null` leaves one out, a patch's title and key apply): listed, keyed, run. Declared `params` are checked
  before it loads (wrong args: `invalid`, nothing loaded) and open the menu's form as a loaded command's do. Its formats
  are listed `lazy`; its kinds and v5 ids are known to the session; its behaviors' overrides are checked at creation and
  applied when it loads.
- **Its menu prefixes** (`stub.prefixes`: `char`, `title`, `placeholder`; a palette prefix is a place, its label
  declared) are the menu's from creation: typing one loads the part (a row says it is loading; a failed load says why,
  its row retries); its `changed` is `plugin.extensions.list`, so as the part lands its rows are the loaded part's
  prefix of that char without a keystroke, and none when the loaded part brings no such prefix.
- **First use loads it**: a run of one of its commands (the plugin's `run` loads first, then runs: one outcome, the
  loaded command's), from the menu, a key or a group (the stub's own run: with a declared `effect`, the runner's run in
  its lane, which loads and runs the loaded command in place, its `check` first: one run, one outcome, its signal, so a
  cancel while it loads runs nothing; without, beside the lane, a load then a replay through the manager with the
  caller's signal, a group's run joining the group: two outcomes, the stub's and the replay's), a file of its format
  (plugin › Loading › Formats), a session naming its kinds or v5 transformers (plugin › Session › Extensions),
  `plugin.extensions.load`, a place's Retry. Calls while it loads share one load. The load is a task (`models.tasks`,
  `Loading <title>`).
- **Checked against the stub** before anything changes (its id, behaviors, formats, prefixes, session kinds with its
  transformers' kinds, v5 translators, sequence tracks: one it does not declare), and its commands once made (one
  undeclared, or one declared and missing): `struct.extension.stub-mismatch` naming them.
- **A failure keeps the stub** (EC-220): the state `failed` with its error, an error issue in the log naming the
  extension, the call `failed` with `detail.code` the failure's; the next use retries (no background retry). A chunk
  gone after a deploy (the bundlers' "dynamically imported module" errors) is `struct.extension.stale`: "A newer version
  is available: reload". A plugin disposed meanwhile: `struct.plugin.disposed`; the part unmounted meanwhile:
  `struct.extension.unmounted`; either way what the load did is undone. Disposal never waits for a chunk.
- **A loaded command's effect is its stub's** when the stub declares one, else `struct.extension.stub-mismatch`.
- **Session kinds** a stub declares are names; a transformer's kind is the language's (`stand.marker` is `stand:marker`,
  the engine's `ms-plugin.x` is `x`; plugin › Session › Data), checked so against the stub: the kind a session's node
  has is the one that loads the part. Its `session.properties` (custom property names) load it for a session whose
  properties node names one (plugin › Loading › Hierarchy).

### Mount

- **`plugin.extensions.mount(extension)`** (F-COMPOSE-6): an eager one activated at once, all or nothing (its failure
  rejects); a lazy one declared as a stub (its commands, its formats `lazy`, its kinds). Resolves with its removal: an
  async function that undoes what it registered (the stub's too); twice is once. An id composed or mounted fails
  `struct.compose.duplicate-id`; a dependency neither composed nor loaded, `struct.compose.missing-dependency`; a format
  id another part reads, `struct.extension.duplicate-format`; after disposal, `struct.plugin.disposed` (before any host
  is made). A lazy mount is all or nothing too: a stub whose formats fail takes its commands back.
- **Concurrency**: one host per plugin, whatever asks for it at once (its creation memoized; disposal meanwhile disposes
  it). An id is taken from the moment its mount starts: a second mount of it is refused (`struct.compose.duplicate-id`)
  until the first ends; a failed one frees it. Loads of one part share one load.
- **Dependent mounts**: a mounted extension's `depends` are kept; the removal of one another mounted extension needs is
  refused (`struct.extension.in-use`, naming it) until that one is removed. Disposal removes in reverse order of
  mounting, so dependents go first.
- A mounted extension's commands are registered and unregistered with the manager; its format list entries come and go
  with it (`FormatRegistry.add`), the list read again once its engine readers are gone.

### Places

The places' contracts as a headless model (`PlacesModel`, `src/extensions/places.ts`; the viewer draws them): the one
list (`PlaceNames`, the design's places in kebab case) and each place's rules (`PlaceContracts`).

- **What a place shows** (`shown(place, ctx, watch?)`): its entries in the order added (the viewer's built-ins first,
  then each extension's as composed), each whose `when` holds for the context, asked again for each (EC-40, EC-222). A
  `when` may return a state: read now and given to `watch` with the entries' `version` and the owners' list, so a view
  that follows them asks again when outside state changes (EC-40). A `when` that throws leaves the entry out, said once
  (`struct.place.when-threw`, a warning; EC-123, EC-321).
- **A lazy owner's entry** (added as a stub) shows as a placeholder (its label, the owner's state, its error, `retry()`:
  `plugin.extensions.load`) until the owner loads; then only its loaded entries show (EC-220). A loaded entry with the
  stub's id (`<owner>.<kind>.<name>`) takes the stub's place in the order, and a place open on the id stays open on it.
- **The viewer holds its places here** (viewer › Places): every entry, the spec's then each viewer part's by its id; a
  per-context place is read with `shown`, a lazy viewer part's Scene other rows are its stubs. The order lists and the
  overrides stay the viewer's (`resolvePlaces`), and so do the rules its shell keeps (one card at a time, a corner's
  cap, a conditional tab giving way, EC-209): `open`, `close`, `active` and `grouped` are the contracts' model, not
  wired to the shell yet (TODO). The owners' list it reads is the viewer's: a lazy part reads `loading` until its viewer
  part's rows are in too.
- **Exclusive places** (a card, a tool mode, an export output, the rail's tabs): `open` closes the one before; `close`
  ends it. A conditional tab whose `when` turns false while open gives way to the one opened before it (EC-209).
- **Grouped places** (a canvas overlay by its corner): each group's first `maxPerGroup`
  (`viewerSpec.overlay.maxPerCorner`, 2) shown, the rest behind its button.
- An entry id twice fails `struct.compose.duplicate-id` (but a loaded entry over its stub's); `add` returns the removal
  (an unmounted extension's entries), which forgets their `when` warnings.
