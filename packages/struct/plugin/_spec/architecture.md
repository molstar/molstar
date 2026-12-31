# Struct\* plugin: architecture

Part of the specification indexed in [README.md](README.md).

## The plugin

- **One object, `StructPlugin`** (`createStructPlugin`, `src/plugin.ts`): `spec`, `config`, `commands`, `api`,
  `behaviors` (plugin › Behaviors), `models`, `issues`, `settle`, `views`, `canvas`, `attachCanvas`, `detachCanvas`,
  `dispose`; the areas add theirs (`events`, `targets`, `on`, `runTask`, `extensions`: plugin › Extensions). A
  `StructView` is its `id`, `size`, `camera` (plugin › Canvas › Camera), `canvas` (its look) and `image()` (plugin ›
  Canvas › Image). Nothing public returns or accepts the engine, a cell, an rxjs observable or an immutable.js value;
  the implementation's internals (`host`, `runner`, `log`) are the plugin's own modules' and its tests'.
- **Entries**: `@molstar/struct-plugin` (the root, `src/index.ts`: plugin › The plugin › Names),
  `@molstar/struct-plugin/default` (`src/default.ts`: the default spec and every built-in feature),
  `@molstar/struct-plugin/spec-full` (every built-in with the canvas given),
  `@molstar/struct-plugin/features/canvas/parts/*` (the canvas's parts and their loaders: plugin › Canvas › Parts),
  `@molstar/struct-plugin/features/{measurement,state-tree,superposition,trajectory,tools}` (one feature alone, as
  `/default` gives it: its folder's `entry.ts`, no internals; `state-tree/index.ts`, `tools/index.ts`),
  `@molstar/struct-plugin/features/camera/headless` (framing as a value, with no view: for an extension that makes its
  camera so), `@molstar/struct-plugin/loci` (`toLoci`), `@molstar/struct-plugin/session-io` (`sessionCodecs`,
  `translateV5`, `sessionTree`, `sessionReads`), `@molstar/struct-plugin/session-scene` (`SavedSession`: plugin ›
  Loading › A scene in a page), `@molstar/struct-plugin/testing` (Node: `testStructPlugin`, `fixtureAssets`,
  `manualClock`), `@molstar/struct-plugin/testing-canvas` (a view with no GPU: `standInCanvasHost`, `fakeImagePass`),
  `@molstar/struct-plugin/commands/menu` (`createStructMenu`: the command menu's model, plugin › Commands › Menu), and,
  from `@molstar/engine-headless`, `headless-canvas-host` (`headlessCanvasHost`: Node's renderer, apart so a browser
  bundle never resolves the native modules; the port's types, `CanvasHost`, are that package's `canvas-host`,
  re-exported from the root as `attachCanvas`'s parameter). A host imports these entries only.
- **An extension's entries**: `/extension` (what its loaded part uses beyond the root: `StructEngineContext`, the
  scene's cell edits, `propertiesNodeOf`, `decoratedParent`, `LoadedStructure`, and for a scene of its own `entryOf`,
  `accessionOf`, `entryFile`, `structureOfNode`, and `withoutPassword` for an address that goes out: plugin › Loading ›
  A scene in a page; its stub imports the root alone), `/image-frame` (an image's region: `drawnCrop`, `autoRegion`, …),
  `/animations` (the engine's exportable animations), `/features/canvas/backends/*`, `/security/policy` (the defaults,
  `judgeRead`), and the modules a `declare module` names: `/commands/table`, `/config`. Fixtures: `/testing-cifs`,
  `/testing-maps`, `/testing-picks`.
- **The default UI's entries**, no contract (`@molstar/struct-viewer` is released with the plugin): `/events/bindings`,
  `/extensions/places`, `/features/canvas/{backend,device,helper-place,look,look-params,model,request}`,
  `/features/keys/remap`, `/features/look/themes`, `/features/sequence`, `/features/sequence/clicks`,
  `/features/{measurement,state-tree,superposition,tools,trajectory}` (a page's scene that needs one takes it here:
  `/default` would bring every feature and both graphics backends into its first picture; `molstar`'s build refuses it),
  `/features/snapshots/links`, `/models/{look-config,overlay}`, `/persistence/{storage,stores}`, `/session/ref-id`. Each
  a module of its own, not one barrel or `/default`: the viewer's start takes no feature's code
  (`viewer/src/_test/menu-chunk.test.ts`). The README lists them for who embeds, `package.json` points there.
- Every entry is named in `package.json`, no `./*`: another subpath does not resolve. Why: the root is what a minimal
  host bundles, so what only the default spec, a converter or a host speaking `@molstar/model` needs is an entry of its
  own (the root measured: `plugin, minimal`, plugin › Performance).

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
| `PluginRegistryEntry`                                                                                                                                                                                                                                | an engine registry entry: a format, a representation type (`@molstar/engine/spec`'s)                                                                          | re-exported                                                            | T    |
| `MmcifFormat`                                                                                                                                                                                                                                        | the mmCIF format entry (reads BinaryCIF too), `Data`'s default                                                                                                | `@molstar/engine`                                                      | V    |
| `CartoonRepr`, `BallAndStickRepr`, `SpacefillRepr`                                                                                                                                                                                                   | representation type entries, `Representation`'s default                                                                                                       | `@molstar/engine`                                                      | V    |
| `StructPreset`, `PresetResult`, `StructureFacts`, `CommonPresetParams`, `CommonPresetValues`, `AutoRule`                                                                                                                                             | a pure preset and what it reads                                                                                                                               | `features/look/presets.ts`                                             | T, V |
| `component`, `repr`                                                                                                                                                                                                                                  | a preset's nodes: a component of a query, a representation (`color`, `colorParams.carbon`, `typeParams`)                                                      | `features/look/presets.ts`                                             | V    |
| `EmptyPreset`, `PolymerCartoonPreset`, `PolymerAndLigandPreset`, `AtomicDetailPreset`, `PurePresets`, `autoPreset`                                                                                                                                   | the stock presets, their list, the auto rule's preset                                                                                                         | `features/look/presets.ts`                                             | V    |
| `StructBehavior`, `StructBehaviorContext`, `StructBehaviors`, `BehaviorInfo`, `BehaviorTrigger`, `BehaviorId`, `BehaviorParams`, `BehaviorOverride`, `Bindings`, `KeyTable`, `StructBehaviorTable`, `StructEventTable`, `StructEventKind`, `EventOf` | a behavior, its table and params, the occurrences it hears                                                                                                    | `behaviors/types.ts`                                                   | T    |
| `Ref`, `SceneKind`, `SceneModel`, `SceneNode`, `SceneNodeKind`, `CellView`                                                                                                                                                                           | a scene node's id, a kind an extension adds, the scene's read side                                                                                            | `models/scene-types.ts`                                                | T    |
| `SessionKind`, `V5Translator`, `V5TranslatorContext`, `V5Cell`, `SessionLevel`, `SessionNode`, `SavedFile`, `SessionOpenReport`                                                                                                                      | a session kind, a v5 translator, a save's and an open's results                                                                                               | `session/types.ts`                                                     | T    |
| `AssetManagerProvider`, `AssetReadSeam`, `StructClock`, `StructStorage`, `StructFile`, `StructFileSink`, `CanvasHost`, `StructMedia*`                                                                                                                | the ports (`manualClock` is `/testing`'s)                                                                                                                     | `engine/ports.ts`, `@molstar/engine-headless/canvas-host`              | T    |
| `memoryStorage`, `bytesFileSink`                                                                                                                                                                                                                     | the headless ports                                                                                                                                            | `engine/ports.ts`                                                      | V    |
| `StructSecurityPolicy`, `HostSecurityDefaults`                                                                                                                                                                                                       | a read policy, one per origin: what `config.security` takes                                                                                                   | `security/policy.ts`                                                   | T    |
| `ImageSizePreset`, `ImageRequest`, `ImageResult`, `ExportPlan`                                                                                                                                                                                       | an image's request and result (`view.image`, `export.image`)                                                                                                  | `features/export/plan.ts`                                              | T    |
| `StructFormat`, `LoadAction`, `LoadEvent`, `LoadResult`                                                                                                                                                                                              | a format an extension reads, a load action, a load's event and result                                                                                         | `load/types.ts`                                                        | T    |
| `LinkCommand`                                                                                                                                                                                                                                        | a step's on-load or a link's command                                                                                                                          | `features/snapshots/links.ts`                                          | T    |
| `StructCommand`, `defineCommands`, `StructCommandTable`, `StructModels`, `StructApi`, `StructOrigin`, `RunScope`, …                                                                                                                                  | the commands, their table, the typed API (as exported)                                                                                                        | `commands/*`                                                           | T, V |
| `DefaultStructPluginConfig`, `applyConfigPatch`, `StructPluginConfig`, `StructPluginConfigPatch`                                                                                                                                                     | the config                                                                                                                                                    | `config.ts`                                                            | V, T |
| `StructCodeCatalog`, `codedError`, `isCodedError`, `StructCode`, `StructIssue`, …                                                                                                                                                                    | the codes, errors and the log's entries                                                                                                                       | `reporting/*`                                                          | V, T |
| `ScenePick` (`PickedAtoms`, `PickedPart`), `ScenePickArgs`, `SavedView`                                                                                                                                                                              | what `scene.pick` takes and answers; a named view (`camera.save-view`, `models.savedViews`)                                                                   | `features/scene/pick.ts`, `features/camera/model.ts`                   | T    |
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
| `sessionCodecs`, `translateV5`, `sessionTree`, `sessionReads`                                                                                                                                                                                        | a session's codecs; a v5 state translated headless; a file's tree; what a session reads that is not in its file                                               | `session/codecs.ts`, `session/v5.ts`                                   | V    |

- **Extending a table** (`StructCommandTable`, `StructModels`, `StructBehaviorTable`, `StructEventTable`) is a
  `declare module '@molstar/struct-plugin'`: the root re-exports the interfaces, and TypeScript merges through it. A
  published package names the interface's own module instead (`@molstar/struct-plugin/commands/table`): rows added
  through the root before a feature's types load hide that feature's rows (`plugin.api.focus`) from whoever imports
  both.

## Packages

- **What it imports**: `@molstar/core`, `model`, `graphics`, `@molstar/engine` (core, never its React UI), and of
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
  built-in's (`StructFeatureContext`) adds `parts` (every eager part, the features then the extensions: what each
  declares is read from there), the engine, `runs.guard`, `checkpoint.add` (plugin › History › Checkpoint), `engineData`
  (the bridge's write of each update: what a derived model follows, plugin › Scene) and `settle.add` (a source of its
  own pending work `settle` waits for). Why: the engine, the guards and the checkpoint are the plugin's insides; an
  extension reaches the engine through its `engineHook` only (plugin › Extensions).
- **`Feature.with(options)`** (`featureWithOptions`): a built-in narrowed by its own options, checked against its PD
  params (`checkArgs`, as a run's args): an unknown key or a value of another kind throws
  `struct.compose.invalid-options` with `field` and `allowed` in `data`. Why: a typo in a host's composition fails where
  it is written.

- **A story** (`StoryPluginSpec`, `@molstar/struct-plugin/story`): the minimal spec with every canvas part, Hover,
  Snapshots and Mvs; no Selection, Focus or Measure, and no pointer binding, so a click or a double click, on an atom or
  beside it, changes no cell, no camera and no history. The pointer's names, a primitive's own link and tooltip and a
  text's links work. Its list of features and command areas is a test: one more is a decision. Why: the scene is what
  the story shows; a viewer's tools change it under the text.

### Built-in features

`core` is always first and never removed (a spec without it, or `overrides.core: null`, fails
`struct.compose.core-missing`): the plugin makes the context, the commands, the history and the log, and its commands
are `history.undo`, `history.redo`, `history.go`. `DefaultStructPluginSpec()` and `MinimalStructPluginSpec()` list the
built-ins as they land (each area adds its feature at its merge); each its own module, `spec-default.ts` and
`spec-minimal.ts`, beside `spec.ts` (the types and helpers, no feature); the root exports the minimal one and its
features, `@molstar/struct-plugin/default` the default one and every feature (plugin › The plugin › Names). The default
is `FullStructPluginSpec(canvas, sequence)` (`@molstar/struct-plugin/spec-full`: every built-in, those two as given)
with every canvas part in the start and every sequence part lazy (plugin › Sequence, Parts); the minimal's canvas has
the two that smooth edges (plugin › Canvas › Parts). Why: a bundle of the minimal spec never reaches the optional
features and the code their lazy chunks share. `security` (the read policy's seam over the assets port, the link guard,
`models.hostsPrompt`) and `settings` (`models.settings`, the stores, `settings.*` and `storage.*`) follow `core` in both
specs: the read policy and the preferences are always there. A built-in's `assets(ctx)` gives a read seam, made before
the engine (`StructAssetsContext`: the config, and the log and run scope bound once the runner exists); the seams
compose in the spec's order over the host's `readSeam`. A built-in's context lists the composed built-ins (`composed`)
and every eager part (`parts`): the settings areas are the parts' `settings` params, and every composed part's label
lines (`labels`) and tools (`tools`), and the pointer input's one hover registration (`input.registerHover`). `hover`
(plugin › Interaction) is in the default spec only: the minimal one has no hover. The settings area of a feature is its
id, or its `settingsArea` (the canvas feature's are `device`); two features giving one area fail creation,
`struct.compose.duplicate-settings-area`. Both specs list `camera`, `canvas` and `export` (the export's rendering and
encoders load with the first image). `volume` and `particles` are the default spec's only (their engine parts are those
features' imports: plugin › Volumes, plugin › Particles). `audio` (plugin › Models › Audio) is the default spec's only,
its player a chunk of its own. `snapshots` (the story, its playback and links, plugin › Session › Snapshots) is the
default spec's only: a minimal host shows no story. `look-menu` (plugin › Presets › Menu: the Preset and Styles groups,
their rows, the preset preview, quick styles, wiggle) is the default spec's only. Why: the bundle bound (12 kB gzipped).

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
run the runner ran: id, args, origin, what made it (`by`, `within`, `group`: Commands › Runner, Who is told), outcome,
duration; a run refused before it starts is none) and `history` (`committed` for a step a lane run or a group recorded,
a gesture's coalesced runs once when the gesture ends, with its `gesture`: a run of one carries `gestureOpen`, so a
listener can wait for it; `undone`, `redone`), `loaded` (a load that made something: its origin, whether the scene was
empty, whether it set the camera itself, what it made, skipped and its issues; plugin › Loading), and `snapshot`
(`applied`, its key: a step shown, once whichever path showed it: `snapshot.*`, playback, or the engine applying its
list's current entry's own snapshot (its keys, a loaded story's first: the bridge's `snapshotApplied`); an edit of the
list (an add, a retake, a move) shows nothing and is none; emitted before the step's on-load commands run; plugin ›
Session › Snapshots). An event object is made only when something hears it.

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

| Id                                          | Trigger                                                                                                                                                 | Effect                                                                                                                                                                                     | Params (default)                                         | On                                 |
| ------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------- | ---------------------------------- |
| `core.behavior.keep-light`                  | event `history`; steps while a keep runs kept once after it, when it read an older history                                                              | `session.keep-light` (safe, view; it reads the tree once no lane run or group is open: `runs.idle`)                                                                                        | none                                                     | with `config.persist.keep.restore` |
| `scene.behavior.properties-on-load`         | event `loaded`: each structure the load made; an undo or a redo is no load, a replay (`history.restoring`) is skipped                                   | `structure.compute-properties` (a commit)                                                                                                                                                  | `properties`: none                                       | off                                |
| `camera.behavior.frame-on-load`             | event `loaded` that made something and did not set the camera itself (a session, a MolViewSpec file that keeps its own); a person's out of view, always | `camera.frame` (everything)                                                                                                                                                                | `when`: `first-load` (into an empty scene), `every-load` | on                                 |
| `core.behavior.pointer-bindings`            | gesture `*`: every surface, before its event                                                                                                            | the table's command for the gesture (plugin › Events › Bindings)                                                                                                                           | `table` (matrix)                                         | on                                 |
| `tools.behavior.canvas`                     | gesture `canvas.click`, key `canvas`, while a tool is on                                                                                                | `tool.pick` with the click's target; Escape: `tool.clear` (plugin › Tools › Tool mode)                                                                                                     | none                                                     | on                                 |
| `core.behavior.keys` (the `keys` feature's) | key `*`: every scope, after a nearer key behavior                                                                                                       | the keymap's command for the key in the nearest scope (plugin › Keys)                                                                                                                      | `table`: none (the commands' own keys)                   | on                                 |
| `sequence.behavior.follow`                  | event `loaded`: its first structure; state `focus`: the focused structure; skipped while a SeqViewSpec is shown and in a replay (`history.restoring`)   | `sequence.show` (view)                                                                                                                                                                     | `focus`: on, `load`: on                                  | on                                 |
| `snapshots.behavior.click-links`            | gesture `canvas.click-link`: a plain click in the Interact mode                                                                                         | `snapshot.follow-link`: its `snapshotKey`'s step, else its link commands (each run as `link`)                                                                                              | none                                                     | on                                 |
| `focus.behavior.on-switch`                  | event `command` of a switch (assembly, model, symmetry); `history` undone, redone when the move cleared a focus                                         | `focus.set` of `focus.lost`                                                                                                                                                                | none                                                     | off                                |
| `focus.behavior.loaded-already`             | event `command`: a person's load that found it all there (`skipped[].refs`), its structures that are shown                                              | `focus.set` of them (plugin › Loading, Loaded already)                                                                                                                                     | none                                                     | on                                 |
| `focus.behavior.surroundings`               | none: the switch; the focus's drawing follows it (plugin › Focus › Surroundings)                                                                        | the focused part and its surroundings drawn (the engine's focus representation)                                                                                                            | v5's focus representation params (from the engine)       | on                                 |
| `particles.behavior.tiles-follow-camera`    | state `camera` (the default view's, mirrored at most once a frame), gated by state `particles` (a list read by tiles)                                   | `particles.stream-tiles` (transient, unrecorded; one in flight, a move meanwhile one more after it, dropped by `unregister`); with no tiled list a move runs nothing and allocates nothing | none                                                     | on                                 |
| `audio.behavior.stop-on-step`               | event `snapshot` (`applied`) while audio plays or loads                                                                                                 | `audio.stop` (transient)                                                                                                                                                                   | none                                                     | off                                |
| `measurement.behavior.tool-keys`            | key `canvas`: Escape while the measure tool measures (else the key goes on)                                                                             | `measurement.cancel`                                                                                                                                                                       | none                                                     | on                                 |

The rest (the background following the UI, annotations) register with their features.

## Lifecycle

- **Creation** (`createStructPlugin(spec, options)`): the config patched over the defaults; the spec checked
  (Composition › Parts); the engine host made (plugin › Engine; `options.assets`, `clock`, `readSeam`); the runner, the
  history and the manager (its `groupHooks` the runner's); each feature's `models`, then every feature's `commands`
  (overridden, adapted, registered at once), its `groups`, then the lazy parts' stubs and the eager extensions' engine
  hooks (plugin › Extensions), then each feature's `init` (awaited: it may be async), all in the composed order; then
  the composed behaviors (plugin › Behaviors › Composed); then it resolves. No canvas until `attachCanvas`, and none
  waited for: the plugin is usable before, and while, its canvas is made (Lifetime).
- **Nothing queued**: what creation always needs is imported statically (the message texts, the formats, the engine
  parts of the composed features), never by an `import()` an `init` awaits. Why: each `init` is awaited in turn, so each
  such chunk is a round trip of its own before the plugin exists, on any host's page (about 20 of them made the start
  longer than its download did), and a budget on the static start did not see its bytes. A composition without the
  feature still carries none of it (`sideEffects: false`, one importer each). A check over the sources finds an `init`
  that waits for one, through the functions it calls (`_lint/creation-imports.mjs`, `pnpm lint` and a quick test). The
  one chunk creation awaits is the extension host's, of the compositions made with it: asked for before the engine is
  made. What is not needed at once loads at its first use, and `init` does not wait for it (MolViewSpec's runtime, the
  particles: Particles › Loaded at first use).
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
- **The canvas's making** (`plugin.canvas`, `CanvasStatus`: `none`, `making`, `ready`, `failed` with its error;
  `EngineViews.status`): `making` from the call of `attachCanvas` until it settles. What needs the canvas waits for it
  (plugin › Commands › Runner), `settle` counts it (`canvas`), a load goes ahead: the attach gives the engine what is
  there. `detachCanvas(id)` or a disposal meanwhile **abandons** it: the id is free at once, the canvas is disposed when
  it is made, its `attachCanvas` rejects (`aborted`, or `struct.plugin.disposed`). A failed one can be asked for again.
  Why: a graphics device takes a second or more on some machines, and nothing else of the plugin needs it.
- **One view** (`config.views.max`, 1): attaching while one is attached, or attaching, fails `struct.view.unsupported`;
  after a detach a new `'main'` can be attached. Why: the engine has one canvas, and it owns the representations' GPU
  objects.
- A host that cannot make its canvas fails `struct.view.create-failed`, the engine's message as detail; it does not
  count against the limit; nor does a canvas the engine refuses (`struct.view.attach-failed`: the engine rolls its side
  back, the canvas is disposed). An id is taken while its view attaches.
- **Re-attaching**: the engine follows each attached canvas (`behaviors.canvas3d.attached`, a stream of the canvas
  attached now, `undefined` after a detach); its own followers (the animation loop's wake, particle tiles' camera) move
  to the new canvas. `behaviors.canvas3d.initialized` tells only the first.
