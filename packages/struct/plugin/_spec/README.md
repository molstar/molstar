# Struct\* plugin: the specification

`@molstar/struct-plugin`: the headless plugin over the Mol\* plugin engine (`PluginContext` of `@molstar/plugin`). This
spec is the rules the code relies on and why; code comments cite its sections (`plugin › Settle`). The code is the truth
for how. Every section a design names has its heading here; a section its area has not built yet says whose it is.

## The plugin

- **One object, `StructPlugin`** (`createStructPlugin`, `src/plugin.ts`): `spec`, `config`, `commands`, `api`, `models`,
  `issues`, `settle`, `views`, `attachCanvas`, `detachCanvas`, `dispose`; the areas add theirs (`events`, `targets`,
  `on`, `runTask`). Nothing public returns or accepts the engine, a cell, an rxjs observable or an immutable.js value;
  the implementation's internals (`host`, `runner`, `log`) are the plugin's own modules' and its tests'.
- **Entries**: `@molstar/struct-plugin` (the public surface, `src/index.ts`), `@molstar/struct-plugin/testing` (Node:
  `testStructPlugin`, `fixtureAssets`, `manualClock`), `@molstar/struct-plugin/engine/canvas-host`
  (`headlessCanvasHost`: Node's renderer, apart so a browser bundle never resolves the native modules).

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
  and its `persistKey`, `runs.scope` (plugin › Commands › Runner). A built-in's (`StructFeatureContext`) adds the
  engine, `runs.guard`, `checkpoint.add` (plugin › History › Checkpoint), `engineData` (the bridge's write of each
  update: what a derived model follows, plugin › Scene) and `settle.add` (a source of its own pending work `settle`
  waits for). Why: the engine, the guards and the checkpoint are the plugin's insides; an extension reaches the engine
  through its `engineHook` only (plugin › Extensions).
- **`Feature.with(options)`** (`featureWithOptions`): a built-in narrowed by its own options, checked against its PD
  params (`checkArgs`, as a run's args): an unknown key or a value of another kind throws
  `struct.compose.invalid-options` with `field` and `allowed` in `data`. Why: a typo in a host's composition fails where
  it is written.

### Built-in features

`core` is always first and never removed (a spec without it, or `overrides.core: null`, fails
`struct.compose.core-missing`): the plugin makes the context, the commands, the history and the log, and its commands
are `history.undo`, `history.redo`, `history.go`. `DefaultStructPluginSpec()` and `MinimalStructPluginSpec()` list the
built-ins as they land (each area adds its feature at its merge); each is its own export. `security` (the read policy's
seam over the assets port, the link guard, `models.hostsPrompt`) and `settings` (`models.settings`, the stores,
`settings.*` and `storage.*`) follow `core` in both specs: the read policy and the preferences are always there. A
built-in's `assets(ctx)` gives a read seam, made before the engine (`StructAssetsContext`: the config, and the log and
run scope bound once the runner exists); the seams compose in the spec's order over the host's `readSeam`. A built-in's
context lists the composed built-ins (`composed`): the settings areas are their `settings` params.

### Parts

- **Ids once**: a feature or extension id twice fails `struct.compose.duplicate-id`; a command id two features register
  fails `struct.compose.duplicate-command` naming both owners; a model name two features give,
  `struct.compose.duplicate-model` (EC-12).
- **Dependencies by id**: one absent fails `struct.compose.missing-dependency` naming the feature and what it needs; a
  cycle fails `struct.compose.cycle` naming the ids around it; one later in the list is moved before its dependent, the
  list's order kept otherwise, with the warning `struct.compose.dependency-order` (an issue of the creation).
- **Overrides by part id**: a feature's id (`null` takes it out, an object patches its fields) or
  `<feature>.command.<command id>` (`null` leaves the command out, an object patches its definition: a title, a key); a
  lazy part's command is checked against its stub. An id nothing registers fails `struct.compose.unknown-override`
  (EC-221); one command overridden under two parts fails `struct.compose.override-conflict`. Why: a host trims or
  renames the default composition without copying it.
- **Every feature left out once still creates** (with what depends on it): tested over the default spec.

## Lifecycle

- **Creation** (`createStructPlugin(spec, options)`): the config patched over the defaults; the spec checked
  (Composition › Parts); the engine host made (plugin › Engine; `options.assets`, `clock`, `readSeam`); the runner, the
  history and the manager (its `groupHooks` the runner's); each feature's `models`, then every feature's `commands`
  (overridden, adapted, registered at once), its `groups`, then each feature's `init` (awaited: it may be async), all in
  the composed order; then it resolves. No canvas until `attachCanvas`.
- **All or nothing** (EC-241): a throw in a feature's `models`, `commands` or `init` disposes what was made, in reverse,
  and rejects with `struct.compose.feature-failed` (`data.id` the feature, `detail` its message); a coded composition
  error passes as it is.
- **Disposal** (`dispose()`, a promise) first stops what is in flight: new runs are refused, an open group ends as
  failed (its checkpoint restored), running runs are aborted and awaited. Then it runs creation backwards, awaiting each
  step: the features' disposals (last first, each may be async), the manager retired, the runner, the engine bridge's
  error stream, the engine host (views, bridge, loop, engine), the log. Twice is once. The commands stay registered: a
  run of a disposed plugin fails `struct.plugin.disposed`; `settle` resolves at once.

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
- **The static built-ins are always on**: the engine's `init()` makes the state, representation, camera and misc
  behaviors and the interactivity and label managers in every composition; a spec cannot remove them.

## Engine bridge

- **One file, `src/engine/bridge.ts`, is the only rxjs** in the plugin (lint). It subscribes to the engine's streams and
  feeds the plugin's own states and streams (`@molstar/core/reactive`): the data tree's changes, the updating flag, the
  tasks, the log, coded errors, the canvas's events. Why: the engine moves off rxjs later; then only this file changes.
- **One write per engine state update**: cell events during an update (the data tree's `isUpdating`) are collected and
  written as one `EngineDataChange` (`changed`, `removed`, `revision`) when it ends; a transaction is one update; a
  change outside an update (a cell's state set) is one write. Why: derived models recompute once per update, not once
  per cell.
- **Zero subscriptions after dispose** (`liveSubscriptions`); its streams complete. The canvas's streams are followed
  while a view is attached (`followCanvas`, `unfollowCanvas`).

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
  to the new canvas. `behaviors.canvas3d.initialized` tells only the first; Prism's sources stay on it, as Prism never
  detaches.

## Ports

The defaults are Node-safe: nothing of `src/engine/` imports the DOM.

| Port      | Default                                                                                                                                                                                                                  |
| --------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `assets`  | a new `DefaultAssetManager` per plugin, disposed with it; a host's manager passed through (`disposeWithPlugin: false` kept); wrapped by the read seams (`AssetReadSeam`: the security feature's policy-checking manager) |
| `storage` | `memoryStorage()`: in memory for the run (`keepsBetweenVisits: false`), values copied in and out as JSON                                                                                                                 |
| `clock`   | `manualClock()`: `now` is `performance.now()`; frame time starts at 0 and moves only by `step(ms)`, which runs the frames asked for before it, once each                                                                 |
| `files`   | `bytesFileSink()`: `save` resolves with the file, nothing is written                                                                                                                                                     |
| `canvas`  | none; `headlessCanvasHost()` on request, importing `@molstar/plugin-headless` and the native `gl` only when a view attaches                                                                                              |

- **The clock drives the engine's loop** (`EngineLoop`): a frame asked for runs the loop's `tick` at the clock's frame
  time, synchronously, and asks again while the canvas has work or a state animation runs. The engine's own loop (the
  global animation frames) is never started. Why: tests and exports step frames deterministically.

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
`log` (`@molstar/ui`'s `LogModel`, plugin › Reporting › Log), `ext` (extensions' models by id), and each feature's
models by name (an extension's under `ext[id]`). Each area adds its names to `StructModels` where it defines them
(`declare module` on `commands/types.ts`).

### Audio

_MARKDOWN's model; its lane writes this section._

## Commands

- **One definition** (`StructCommand`): `@molstar/ui`'s `CommandDefinition` over the plugin's context, plus `effect`
  (required), `safe`, `cancellable`, `reshapesScene`, `view`, `dryRun`, `coalesce`, `needs`, `record`.
  `run(args, ctx, signal, options)` returns ui's `CommandResult` with typed `data` and fails by throwing a coded error.
  No views in a definition. `plugin.commands` is ui's `CommandManager` itself.
- **The adapter** (`toDefinition`) makes each one ui's definition: `needs` folded into `when` (a need not composed:
  `blocked`, `struct.command.needs-missing`, `data.needs`; `page` is never composed headless), `run` through the runner;
  `definitionOf` finds the Struct\* definition again.

### Effects

`commit` (the document; one step), `view`, `transient`, `read`, `output` (beside the lane or in it, ui's §4.7),
`history` (undo, redo: refused while the lane is busy, EC-130). A `view`, `transient`, `read` or `output` run is checked
against what it changed while no lane run started meanwhile (`config.commands.checkEffects`, on unless a production
build): a change of the engine's data tree or of a checkpoint level's revision is logged as `struct.command.effect`
(warning). Why: a misdeclared effect breaks undo and concurrency silently.

### Ids

`<area>.<verb>` or `<area>.<verb>-<noun>`, kebab-case; an extension's area is its id. _CMD completes this section._

### Runner

- **Every run** gets a run id (the log's context), its read scope (`options.scope`, else
  `{ origin: options.origin ?? 'person' }`: its own, never the lane's), passes the guards (`runs.guard`: a refusal fails
  the run with its code before anything runs; the security part's link check), then its effect's path. A failure that is
  not an abort is logged at error with its code, command and run.
- **`scope()`** is the scope of the lane run in flight (its origin and what the read policy added), `undefined` between
  runs: the policy-checking asset manager judges every read by it. Why: one lane run at a time, so the lane's scope is
  the scope of every read it causes; a page has no async context.
- **`runs.finish(work)`**: work every lane run (a commit or a group) does after its own, inside its transaction and
  step, before the step is recorded: what a feature keeps derived in the document (style layers' compiled cells). Why: a
  derived write outside a run would have no checkpoint and could land inside the next run.
- **A step's label** is the command's title unless its run names it (`StructCommandReturn.label`: "Preset: <title>").
- **`StructFeatureContext.commands`** is `Pick<StructCommandManager, 'group'>`: a lane command composes others in a
  `group` joined by its run's own signal (the manager's `options.signal`).

### Typed

`StructCommandTable` maps every built-in id to its args and result; each area adds its ids where it defines them
(`declare module '…/commands/table.js'`). `run`'s args are required when a command has a required field, its result is
the table's, a dry run's value `StructDryRunTable`'s (else a `SceneDiff`); an extension's id runs untyped.
`plugin.api.<area>.<camelVerb>` is generated from the ids (`createApi`: a helper made once per name, `then` never one)
and runs the same command. **Probes**: `src/_test/api-types.ts`, in the package's `tsconfig` `files`, holds a
`@ts-expect-error` per typed path; `tsc -b` fails when a probe's line compiles. Every lane that adds typed commands adds
its probes.

### Conformance

`checkConformance(plugin, { cases, skip, checks })` runs every registered command through `ConformanceChecks`: an
unknown key is `invalid` naming it (EC-246); `describe` and a run agree; a run returns an outcome and never throws; the
effect matches what changed (the document compared by value: the engine's tree as JSON and each level's checkpoint); a
`commit` that changed something is one step and its undo restores the document; `changed: false` adds no step (EC-9); a
failed commit leaves nothing. A lane's checks join `ConformanceChecks` at its merge; every lane's commands enter the
suite through the default composition.

### Results

A run returns ui's `RunOutcome` (`StructResult`), never thrown; a failure's specific code is `detail.code` (a thrown
coded error's `code`, with its `data`), cataloged in plugin › Codes. A need missing is `blocked`
(`struct.command.needs-missing`). _CMD completes this section._

### Links

- A link and a snapshot's on-load commands run as origin `link`; only commands flagged `safe` run, and
  `config.security.linkCommands` (default `'safe'`; a list of ids or `area.*`) only narrows them. A refused link is
  `struct.security.link-refused`, its reason naming the command ("runs `data.load-url`: not allowed from a
  description").
- The flag's rule, in the conformance suite (`checkSafeFlag`): a safe command's effect is `view`, `read` or `transient`;
  a `commit` one is safe only when it changes nothing but visibility; `settings.*` and `storage.*` never are, and a link
  refuses them even when flagged (they change what the person keeps). Why: the flag sits where the effect is known.

## History

- **A `commit` run is one step** (`@molstar/ui`'s `HistoryModel.run`, labelled by the command's title) taken in one
  engine transaction (`state.data.transaction`, its own revert on a throw) with a checkpoint; a run that throws or
  aborts restores it (F-HIST-1); `changed: false` is no step (EC-9). A run inside a lane run or a group is part of its
  step (`within`), never a step of its own.
- **Gestures coalesce** (EC-134): runs with the same `gesture` and the definition's `coalesce` key are one step, its
  checkpoint taken at the first (an open history group keyed by both); another run closes it.
- **Undo is a command**: `history.undo`, `history.redo`, `history.go { step }` (the position after `step`), effect
  `history`. Refusals are `blocked` from `when` with their code: `struct.history.nothing-to-undo`, `…nothing-to-redo`,
  `…too-old` (past the kept checkpoints, EC-131), `…unsafe` (a change outside commands, `history.invalidate`, EC-133); a
  move to the latest step `struct.history.latest`, to an unknown one `struct.history.not-in-history`.
- **Bounds**: `config.history.limit` steps keep their checkpoint (the history's `checkpoints`); past
  `config.history.maxCheckpointBytes` over every kept checkpoint (each estimated as the latest's size), the window
  shrinks, the oldest "Too old to undo", said once (`struct.history.checkpoints-dropped`, EC-132), and grows back when
  it fits; no per-step budget turns undo off. An undo slower than `config.history.applyBudgetMs` is said
  (`struct.history.slow-step`).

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

_CMD writes this section._

## Targets

_SEL writes this section._

### Resolution

_SEL writes this section._

## Reporting

### Tasks

_CMD writes this section._

### Codes

Two code systems: a run's class (`RunErrorCode`: `invalid`, `blocked`, `not-found`, `aborted`, `failed`) for control
flow, and a specific code `struct.<area>.<what>` for what exactly happened, cataloged (plugin › Codes). Cancellation is
`aborted`, never a failure and never logged.

### Log

- **One log**: `plugin.models.log` is `@molstar/ui`'s `LogModel` (bounded, `config.reporting.log.max`); the four fields
  reporting adds beside an entry (`code`, `context` `{ command, run, open }`, `action`, `count`) are kept by entry id
  until ui's entry has them (`StructLog.entries` reads both). Debug entries only with `config.reporting.log.debug`.
- **A repeated entry is one entry** (`config.reporting.log.mergeRepeats`, `per-run`): the same code, source, kind and
  run or open raises the first one's `count` (EC-333); a run that ended starts anew.
- **An issue is an entry of an open** (`report`): creation is open 0, `beginOpen` starts the next; `plugin.issues` lists
  the current open's issues, cleared by the next open. A feature's `report` inside a run carries the run.
- A failed run logs its message at error with its code, command and run; engine errors arrive from the bridge as
  `struct.engine.*` issues.

## Codes (the catalog)

Every specific code the plugin raises (`StructCodeCatalog`, `src/reporting/codes.ts`); a test checks that the sources
raise only these, that a test raises each, and that this table lists each. Class `issue` is a log entry, `error` what
creation, `attachCanvas` or `settle` reject with.

| Code                                   | Class     | Message                                                                 | When                                                                                                                           |
| -------------------------------------- | --------- | ----------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ |
| `struct.compose.core-missing`          | error     | A spec needs the core feature first                                     | creation: `core` is not the first feature                                                                                      |
| `struct.compose.duplicate-id`          | error     | Two parts have the id "{id}"                                            | creation: a feature or extension id twice (EC-12)                                                                              |
| `struct.compose.missing-dependency`    | error     | "{id}" needs "{dependency}", which is not composed                      | creation: a dependency absent (EC-12)                                                                                          |
| `struct.compose.cycle`                 | error     | Features depend on each other in a cycle: {ids}                         | creation: a dependency cycle (EC-12)                                                                                           |
| `struct.compose.dependency-order`      | issue     | "{dependency}" was moved before "{id}", which needs it                  | creation: a dependency later in the list (a warning)                                                                           |
| `struct.compose.unknown-override`      | error     | No part "{id}" to override                                              | creation: an override of an id nothing registers (EC-221)                                                                      |
| `struct.compose.override-conflict`     | error     | The command "{id}" is overridden through "{a}" and "{b}"                | creation: two overrides name one command under two parts                                                                       |
| `struct.compose.invalid-options`       | error     | "{id}" options: {problem}                                               | `Feature.with(options)`: options its params refuse                                                                             |
| `struct.compose.duplicate-model`       | error     | Two features give the model "{name}"                                    | creation: a model name twice                                                                                                   |
| `struct.compose.duplicate-command`     | error     | The command "{id}" is registered by "{a}" and "{b}"                     | creation: a command id twice, naming both owners (EC-12)                                                                       |
| `struct.compose.feature-failed`        | error     | "{id}" could not be created: {message}                                  | creation: a feature’s models, commands or init threw; what was made is disposed (EC-241)                                       |
| `struct.compose.engine-conflict`       | error     | Parts '{a}' and '{b}' set the engine's {what} differently               | creation: two parts list one behavior or config item with other values                                                         |
| `struct.engine.init-failed`            | error     | The engine could not be created                                         | creation: the engine’s `init()` threw (its message as detail)                                                                  |
| `struct.engine.error`                  | issue     | The engine reported an error                                            | an engine error log line (its message as detail)                                                                               |
| `struct.engine.cell-failed`            | issue     | A step of the data failed                                               | an engine cell that failed (its error as detail)                                                                               |
| `struct.view.unsupported`              | error     | At most {max} views can be attached                                     | `attachCanvas` past `config.views.max`, or an id attached already                                                              |
| `struct.view.create-failed`            | error     | The canvas could not be made                                            | `attachCanvas`: the host’s canvas threw                                                                                        |
| `struct.view.attach-failed`            | error     | The canvas could not be attached                                        | `attachCanvas`: the engine refused the canvas                                                                                  |
| `struct.plugin.disposed`               | failed    | The plugin is disposed                                                  | a run after `dispose`                                                                                                          |
| `struct.plugin.settle-timeout`         | error     | Not settled after {ms} ms: {pending}                                    | `settle` past its timeout, naming what is pending                                                                              |
| `struct.command.effect`                | issue     | "{id}" is a {effect} command but changed the document                   | development builds: a `view`, `transient`, `read` or `output` run changed what a commit changes                                |
| `struct.command.needs-missing`         | blocked   | "{id}" needs {needs}                                                    | a need of the command is not composed (`data`: the needs)                                                                      |
| `struct.history.nothing-to-undo`       | blocked   | Nothing to undo                                                         | `history.undo` with no step                                                                                                    |
| `struct.history.nothing-to-redo`       | blocked   | Nothing to redo                                                         | `history.redo` with nothing undone                                                                                             |
| `struct.history.not-in-history`        | not-found | That step is not in the history                                         | `history.go` to an unknown step                                                                                                |
| `struct.history.latest`                | blocked   | That is the latest step                                                 | `history.go` to the step already latest                                                                                        |
| `struct.history.too-old`               | blocked   | Too old to undo                                                         | a step past the kept checkpoints (`config.history.limit`, EC-131)                                                              |
| `struct.history.unsafe`                | blocked   | Changed outside the history: cannot undo                                | a step before a change outside commands (EC-133)                                                                               |
| `struct.history.checkpoints-dropped`   | issue     | Undo keeps the last {kept} steps: the scene is large                    | the checkpoints past `config.history.maxCheckpointBytes`, said once (EC-132)                                                   |
| `struct.history.slow-step`             | issue     | Undoing "{label}" took {ms} ms                                          | a restore past `config.history.applyBudgetMs`                                                                                  |
| `struct.scene.not-found`               | not-found | No {what} "{ref}"                                                       | a scene command names a node that is not there, or not of its kind                                                             |
| `struct.target.unreadable`             | invalid   | "{text}" is not a keyword, a node or a MolScript query                  | a component reads text it cannot read without the target reader                                                                |
| `struct.target.unknown-keyword`        | invalid   | No keyword "{keyword}"                                                  | a target names a keyword no component type has                                                                                 |
| `struct.target.cannot-combine`         | invalid   | "{keyword}" cannot be combined                                          | a combination of a keyword with no query                                                                                       |
| `struct.target.no-structure`           | failed    | No structure to apply it to                                             | a target with no current structure (F-STRUCT-8)                                                                                |
| `struct.target.not-found`              | not-found | The target selects nothing                                              | a camera move to a target with no atoms                                                                                        |
| `struct.component.no-target`           | invalid   | Nothing to modify by                                                    | `component.modify` without a target                                                                                            |
| `struct.structure.no-assembly`         | invalid   | "{label}" has no assembly "{id}"                                        | `structure.set-assembly` of an id the model lacks (`data.assemblies`)                                                          |
| `struct.structure.no-model`            | invalid   | "{label}" has no model {index}                                          | `structure.set-model` past the trajectory                                                                                      |
| `struct.structure.no-models`           | failed    | "{label}" has one model                                                 | `structure.set-model` of a structure with no trajectory of models                                                              |
| `struct.structure.no-symmetry`         | invalid   | "{label}" has no "{symmetry}"                                           | `structure.set-symmetry` of a kind its model does not offer                                                                    |
| `struct.structure.no-bonds`            | invalid   | No bonds "{provider}" for "{label}"                                     | `structure.set-bonds` of a provider not composed or not applicable (`data.providers`)                                          |
| `struct.structure.no-unit-cell`        | failed    | "{label}" has no unit cell                                              | `structure.show-unit-cell` of a model without a cell                                                                           |
| `struct.representation.unknown-type`   | invalid   | No representation type "{type}"                                         | `representation.set` of a type not composed                                                                                    |
| `struct.representation.no-path`        | invalid   | No param "{path}"                                                       | `representation.update` of a path its params lack                                                                              |
| `struct.view.none`                     | blocked   | No view is attached                                                     | a camera command headless                                                                                                      |
| `struct.view.not-found`                | not-found | No view "{view}"                                                        | a camera command naming a view other than the one there is                                                                     |
| `struct.properties.failed`             | issue     | "{label}" failed: {message}                                             | a custom property that failed to compute or fetch (EC-262)                                                                     |
| `struct.properties.unknown`            | issue     | No property "{id}"                                                      | a property no provider registers                                                                                               |
| `struct.properties.not-applicable`     | issue     | "{label}" does not apply to "{structure}"                               | a property its provider refuses for that structure                                                                             |
| `struct.properties.no-structure`       | issue     | No structure "{ref}"                                                    | a property asked of a structure that is not there                                                                              |
| `struct.compose.assets-outside-policy` | error     | "{id}" gives a read seam after the read policy: it would read around it | creation: a built-in's `assets` listed after the security feature's                                                            |
| `struct.compose.policy-not-built-in`   | error     | The read policy "{id}" must be a built-in feature                       | creation: the security feature as an extension or a lazy part (it would read unjudged)                                         |
| `struct.security.location-refused`     | issue     | {location}: {reason}                                                    | a read the policy refuses (scheme, host, private network, a body from a file)                                                  |
| `struct.security.host-unconfirmed`     | issue     | The host {host} is not confirmed                                        | a file's host outside the list before Allow once, or after Cancel (EC-282)                                                     |
| `struct.security.bound-exceeded`       | issue     | {what}: {size}, more than {bound}                                       | a size a file sets past its bound; a read past its time or size (EC-280, EC-287)                                               |
| `struct.security.link-refused`         | failed    | runs `{id}`: not allowed from a description                             | a `link` run of a command not flagged safe, or past `linkCommands` (EC-284)                                                    |
| `struct.security.redirect-refused`     | issue     | A redirect to a refused location: {reason}                              | a redirect hop judged as a new read and refused (EC-283)                                                                       |
| `struct.security.credentials-refused`  | issue     | A location with credentials in it is not read                           | a location with a user or a password (EC-288)                                                                                  |
| `struct.storage.unavailable`           | failed    | This browser does not keep data now                                     | a save when nothing can be kept; a storage that throws (said once, EC-243)                                                     |
| `struct.storage.full`                  | failed    | Not kept: {store} holds {taken}                                         | a save past its store budget or a full storage (EC-291); a preference past its budget                                          |
| `struct.storage.dropped`               | issue     | The kept {store} are not read; the defaults are used                    | a kept value of a newer or unknown version, or a migration that threw (EC-290)                                                 |
| `struct.storage.confirm-required`      | invalid   | Forget everything asks first: run it with confirm                       | `storage.clear` run without `confirm` (its check refuses, `field: confirm`)                                                    |
| `struct.storage.no-items`              | invalid   | {store} keeps no items to forget by id                                  | `storage.forget` of a preference store with an `id` (its check refuses, `field: id`)                                           |
| `struct.settings.invalid`              | invalid   | Unknown settings area or value: {problem}                               | `settings.set` with an unknown area, name or a value out of range (EC-246)                                                     |
| `struct.settings.dropped`              | issue     | The kept {area} settings no longer fit; the defaults are used           | a kept area its params refuse, at load                                                                                         |
| `struct.preset.unknown`                | invalid   | No preset "{id}"                                                        | `structure.apply-preset` of an id the registry lacks                                                                           |
| `struct.preset.not-applicable`         | invalid   | {reason}                                                                | a preset whose `applies` refuses a structure (its reason), a hierarchy preset on a loaded structure                            |
| `struct.preset.wrapped`                | failed    | "{id}" is an engine preset: it applies for real, with no preview        | a build or a dry run of a wrapped preset                                                                                       |
| `struct.preset.failed`                 | failed    | The preset failed: {message}                                            | a preset whose build or apply threw (nothing is left changed)                                                                  |
| `struct.preset.missing-type`           | issue     | No representation type "{type}": skipped                                | a preset naming a representation type not composed (a warning)                                                                 |
| `struct.preset.missing-theme`          | issue     | No color theme "{name}": the representation's default is used           | a preset naming a color theme not composed (auto's quality theme without its extension; a warning)                             |
| `struct.preset.no-title`               | invalid   | A saved preset needs a title                                            | `preset.save-current` with an empty title                                                                                      |
| `struct.preset.not-kept`               | issue     | Not kept (no query to write them as): {labels}                          | `preset.save-current` of components whose targets do not generalize (info)                                                     |
| `struct.preset.not-saved`              | not-found | No saved preset "{id}" of yours                                         | `preset.remove-saved` of an app preset or an unknown one                                                                       |
| `struct.theme.unknown`                 | invalid   | No color theme "{name}"                                                 | `color-by` or a preview of a theme not composed                                                                                |
| `struct.theme.not-applicable`          | invalid   | "{label}" does not apply here                                           | `color-by` of a theme that applies to none of the target structures (`data.field`), an annotation the structure lacks (EC-310) |
| `struct.theme.no-representation`       | failed    | Nothing shown there to color                                            | `color-by` of a target with no representation                                                                                  |
| `struct.theme.bad-palette`             | invalid   | No palette "{palette}"                                                  | `set-palette` of an unknown name or a list with a non-color                                                                    |
| `struct.layer.bad-value`               | invalid   | A {kind} layer value is {what}                                          | a layer value of the wrong kind (a color, 0 to 1, a material, clipping groups, `clear`)                                        |
| `struct.layer.bad-target`              | invalid   | A layer holds a query, never atoms                                      | a layer over a bundle (a layer re-resolves on a structure change)                                                              |
| `struct.layer.not-found`               | not-found | No style layer "{ref}"                                                  | a layer command naming a layer that is not there                                                                               |
| `struct.layer.many`                    | issue     | {count} style layers on "{label}": many layers slow updates             | past `config.themes.layers.maxPerStructure` (a warning, never a refusal)                                                       |
| `struct.look.bad-value`                | invalid   | {problem}                                                               | `look.set` with an unknown key or a value its param refuses (`data.field`)                                                     |

## Errors

- **Engine errors are wrapped at the bridge** (`bridge.run(code, work, message)`, `wrapEngineError`): a coded error with
  the plugin's code and message, the engine's message as `detail`, the original as `cause`; a coded error passes through
  unchanged. An engine error log line is `struct.engine.error`; a cell that failed, `struct.engine.cell-failed`.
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
| volume streaming                | `pendingWork` (until the last job queued has run)                                                                                                    | `streaming`     |
| scheduled immediates and timers | `pendingWork.schedule`                                                                                                                               | `scheduled`     |
| the bridge's writes             | collected and not written                                                                                                                            | `bridge`        |
| a frame (with `frames`)         | the canvas not idle (`Canvas3D.isIdle`) or a state animation; on a manual clock settle steps it a frame (`frameMs`)                                  | `frame`         |

- The plugin passes its own sources too (its commands, lazy parts, properties).
- **Options**: `timeoutMs` (`config.settle.timeoutMs`, 30,000; `Infinity` waits for ever), `signal` (rejects with
  `aborted`), `frames` (`config.settle.frames`, true), `onTimeout` (`reject` with `struct.plugin.settle-timeout` naming
  each pending kind and label, the list on `error.pending`; `resolve` returns `{ settled: false, pending }`).
- Sources with a change signal wake the wait; the rest are read again every `pollMs` (4). Settle waits on real timers;
  under fake timers its timeout message says so.
- An abort is checked before settle resolves, so an aborted signal never reads as settled.

## Performance

| Representative                                                                                             | Budget                                                       | Lane                                                                           | Now (Apple M4, Node, slice 1)                                                  |
| ---------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------ | ------------------------------------------------------------------------------ | ------------------------------------------------------------------------------ |
| startup, the cold process (the bundle's module evaluation and `createStructPlugin` resolved, default spec) | ≤ 1.5× the bare engine's and ≤ 400 ms                        | heavy (`_test/startup.test.ts`; quick: `lifecycle.test.ts` creates both specs) | bare 75.7 ms, plugin 78.0 ms (1.03×); creation 4.6 and 5.9 ms                  |
| heap after startup                                                                                         | ≤ the bare engine's + 15 MB                                  | heavy (same file)                                                              | bare 13.8 MB, plugin 14.1 MB                                                   |
| checkpoint at 10,000 cells                                                                                 | ≤ 50 ms taken; a full history's checkpoints ≤ 20 MB retained | heavy, quick at 900 cells (`_test/checkpoint.test.ts`)                         | 0.00 ms taken; 10 kept retain 0.04 MB; restore 19.3 ms                         |
| bundle over the engine, gzipped                                                                            | ≤ +120 kB minimal, ≤ +350 kB default                         | `node packages/struct/_measure/sizes.mjs`                                      | minimal 983.7 kB, default 983.8 kB (below the engine's: no area's feature yet) |
| a preset's facts of a real structure; the catalog's builds on them                                         | ≤ 250 ms (off the frame) at 1,000,000 atoms; ≤ 16 ms         | heavy, quick at 10,000 (`features/look/_test/build.test.ts`)                   | within both bounds (heavy lane green)                                          |

The startup and heap are each a fresh process of a production bundle (esbuild, Node), the bare engine's made from the
same composed engine spec, taken in turn, the best of five (startup) or three (heap); bundles and processes are heavy by
nature. The areas add their rows.

## Configuration

The core's `config.<area>.<item>` (`CoreConfig`, `src/config.ts`); each area's type joins `StructPluginConfig` and its
defaults `DefaultStructPluginConfig()` at its merge. A spec's patch is applied by item at any depth (lists and functions
whole).

| Item                                                         | Default                                                                                 |
| ------------------------------------------------------------ | --------------------------------------------------------------------------------------- |
| `config.settle.timeoutMs`, `frames`, `pollMs`, `frameMs`     | 30,000; true; 4; 1000 / 60 (plugin › Settle)                                            |
| `config.views.max`, `defaultId`                              | 1; `'main'`                                                                             |
| `config.engine.behaviors`                                    | `'features'`                                                                            |
| `config.history.limit`                                       | 10 steps keep their checkpoint                                                          |
| `config.history.maxCheckpointBytes`                          | 200 MB, estimated retained heap                                                         |
| `config.history.applyBudgetMs`                               | 500                                                                                     |
| `config.preview.maxAtoms`                                    | 500,000                                                                                 |
| `config.keybindings`                                         | none                                                                                    |
| `config.commands.checkEffects`                               | on, unless a production build                                                           |
| `config.reporting.tasks.showAfterMs`                         | 500                                                                                     |
| `config.reporting.log.max`, `debug`, `mergeRepeats`          | 1,000; off; `'per-run'`                                                                 |
| `config.reporting.toast.minSeverity`, `holdMs`               | `'warning'`; 4,000                                                                      |
| `config.scene.current.rule`                                  | `named`, `focused`, `selection`, `visible`                                              |
| `config.scene.facts.lazy`                                    | true                                                                                    |
| `config.scene.visibilityUndoable`                            | true                                                                                    |
| `config.scene.switch.focus`                                  | `clear`                                                                                 |
| `config.scene.switch.emptyComponents`                        | `keep`                                                                                  |
| `config.component.fromSelection.maxRanges`                   | 1,000                                                                                   |
| `config.component.reresolveOnFrame`                          | false                                                                                   |
| `config.properties.autoAttach`                               | none                                                                                    |
| `config.camera.historySize`                                  | 20                                                                                      |
| `config.camera.durationMs`                                   | 250                                                                                     |
| `config.security.host`                                       | `'embedded'` (the app `app`, a server `node`, `testStructPlugin` `test`)                |
| `config.security.app`, `embedded`, `node`, `test`            | plugin › Security › Defaults                                                            |
| `config.security.base`, `root`, `dataUrlMaxBytes`            | none; none; 16 MB                                                                       |
| `config.security.bounds.*`, `linkCommands`                   | plugin › Security › Bounds; `'safe'`                                                    |
| `config.persist.*`                                           | plugin › Persistence › Stores (sessions off, restore off, `crossTab: 'reread'`, 500 ms) |
| `config.presets.defaultRepresentation`, `defaultHierarchy`   | `'auto'`; `'default'` (a load's)                                                        |
| `config.presets.auto.sizeThresholds`, `gapRatio`             | `'engine'`; 3 residues per gap                                                          |
| `config.presets.auto.qualityTheme`, `qualityThemeName`       | on; `'plddt-confidence'`                                                                |
| `config.presets.applyMode`, `preview`                        | `'keep-mine'`; on                                                                       |
| `config.presets.saved`, `omit`                               | none; none                                                                              |
| `config.themes.palette.default`, `legacy`                    | `'default'`; `'standard'`                                                               |
| `config.themes.swatches.extra`                               | white, light grey, grey, dark grey, black                                               |
| `config.themes.preview.maxElements`, `budgetMs`, `cacheSize` | 512; 4; 256                                                                             |
| `config.themes.layers.maxPerStructure`, `samePlace`          | 64 (a warning); `'replace'`                                                             |
| `config.themes.someApplicable`, `annotations`                | `'listed'`; uncertainty, secondary structure, sequence, residue name                    |

`config.scene.switch.focus` and `config.component.fromSelection.maxRanges` are read by the selection model (focus on a
switch, components from the selection), `config.component.reresolveOnFrame` by trajectory playback; the scene model
reads the rest.

## Testing

- **`testStructPlugin(options)`** (`@molstar/struct-plugin/testing`): the minimal spec plus the features a test names
  (or `replace`), its config and overrides, a fixture asset manager, a manual clock. Every test of the package uses it,
  never a hand-built plugin; one plugin per quick-lane file where the tests can share it.
- **`fixtureAssets(...names)`**: reads `data/examples/<name>` for a URL whose last segment (or `fixture:<name>`) names
  one; any other URL fails at once ("Not a fixture"). Tests never reach the network.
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

### Kinds

- **A registry** (`kinds`, `registerKind`): the first kind whose `match` takes a cell makes its node; registered kinds
  are tried before the built-ins (a later one first), and registering derives the scene again. A cell no kind matches is
  plumbing and **hidden**, never an "unknown" row (`scene.describe { hidden }` lists them).
- **The built-ins** (`src/models/scene-kinds.ts`): a structure from a model or a trajectory (a root), a component (in
  its structure's Components), a structure representation (under its nearest node), measurements (roots), a volume and
  its representations, a particle list and its representations, a shape. Data, parse, trajectory, model, a conformation
  transform, custom properties: plumbing.
- `parent` is a ref, `skip-to-parent` (the nearest ancestor that is a node) or undefined (a root);
  `CellView.structureRef` is the nearest structure-kind ancestor.

### Visibility

- A node's `visible` is its cell's own eye (`isHidden`). `scene.set-visibility`, `component.set-visibility` and
  `representation.set-visibility` set it as desired state (`config.scene.visibilityUndoable`: a commit, coalesced per
  gesture, or view state).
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
- Facts once read stay computed: a new version (a switch, the structure's object made after the read) computes them
  again, never leaving them `pending`.
- **Entities** is a lazy group: `children(id, 'entities')` starts it (a Loading row meanwhile, EC-36), entity rows
  (`<structure>/entities/<entity>`) with their chain rows under them; an expanded group is computed again for a new
  version. 2,000 chains list under a frame once computed (heavy).
- The model's pending lazy work is a settle source (`derived`).

### Components

- **A component is a target** (a keyword, `all`, a query, an expression, a bundle, a combination), compiled into the
  engine's component cell (`static`, `script`, `expression`, `bundle`), so the engine re-resolves it when its structure
  changes. The target is kept on the cell (a `struct:target:` tag) for its text and combinations; the params alone give
  it back too.
- **No duplicates**: the same structure and compiled target return the existing component, `changed: false` (EC-9).
- **Modify** combines targets (`union`, `subtract`, `intersect`) as one flat list per operation, never atoms; a target
  already included or subtracted changes nothing.
- `@<node>` names a component (its target) or a structure (all of it); any other ref is `struct.scene.not-found`.
- Text a component reads alone: a keyword, `all`, `@<node>`, a MolScript query; other text is the target reader's.
- An empty component is kept (`config.scene.switch.emptyComponents`: `keep`) or removed (`nullIfEmpty`).

### Switches

- **A switch updates the structure cell's params in place** (`structure.set-assembly`, `.set-symmetry`; `.set-model` the
  model cell's index): the structure's id stays, the engine derives what hangs from it again: components re-resolve from
  their targets, representations and their params stay. An assembly without an id is the first one.
- A transform is the structure's conformation decorator, inserted the first time, its matrix written after; reset writes
  the identity. A removal takes the structure's plumbing up to the first ancestor holding anything else.

### Commands

Every command is desired state (EC-9: the same call twice is `changed: false`) and fails by throwing a coded error (the
catalog's `struct.scene.*`, `struct.target.*`, `struct.component.*`, `struct.structure.*`, `struct.representation.*` and
`struct.view.*` rows).

| Feature          | Commands                                                                                                                                                     | Effect        |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------- |
| `data`           | (the formats' engine entries; loads are the loading area's)                                                                                                  |               |
| `scene`          | `scene.set-visibility` (a node, or `<structure>/components`: the group's eye), `scene.describe`                                                              | commit / read |
| `structure`      | `structure.set-assembly`, `.set-model`, `.set-symmetry`, `.set-bonds`, `.show-unit-cell`, `.transform`, `.reset-transform`, `.remove`, `.compute-properties` | commit        |
| `component`      | `component.add`, `.modify`, `.rename`, `.set-visibility`, `.remove`, `.list`; `contents.get`, `contents.set-visibility`                                      | commit / read |
| `representation` | `representation.set`, `.update` (a path; a mapped `name` starts from its defaults), `.remove`, `.set-visibility`                                             | commit        |
| `camera`         | `camera.frame`, `.reset`, `.back` (its own history, `config.camera.historySize`), `.orient`, `.set-projection`, `.snapshot`, `.set`                          | view / read   |

- Camera commands need a view (`when`); a `view` other than `main` is `struct.view.not-found`.
- **The Components group's eye** (F-SCENE-2): off hides the shown components and keeps which on the structure cell (a
  `struct:components-hidden:` tag, so in a session); on shows exactly those again. A component added while it is off is
  shown: the eye hid what was there, and what is added is what the person wants to see.
- **Hidden contents** (F-COMP-5): `contents.set-visibility` hides an entity or chain (an Entities row,
  `@<structure>/entities/<entity>[/<chain>]`) or any target from every component of the structure, kept on the structure
  cell (`struct:contents-hidden:`); each component selects its target less them, so an emptied one comes back when
  shown. An Entities row's `visible` says whether it is hidden.
- **Bonds** (F-STRUCT-3): the structure cell's `bonds` choice; the `structure` feature brings the `none` and `per-unit`
  providers beside the built-in. **The unit cell** (F-STRUCT-4): the model's unit-cell shape, made the first time, then
  its eye.

## Properties

`plugin.models.properties` (`src/models/scene-properties.ts`): the engine's providers compute or fetch; the plugin adds
the lifecycle.

- **On demand**: `ensure(structure, property)` attaches through the engine's task (a settle source, `property`); nothing
  attaches on load but `config.properties.autoAttach`.
- **A status per structure**: `absent`, `computing`, `ready`, `failed` with its issue (`struct.properties.failed`,
  `.unknown`, `.not-applicable`, `.no-structure`).
- **Cancellable** (EC-263): `cancel`, or the signal of `ensure`, sets it absent at once and aborts the task; a result
  that lands after is dropped.
- **Kept by structure version**: a structure gone drops its properties; one changed (a switch) drops them and attaches
  again those that were on or attaching.

## Selection

_SEL writes this section._

### Channels

_SEL writes this section._

### Named

_SEL writes this section._

## Focus

_SEL writes this section._

## Measurements

_SEL writes this section._

## Interaction

_HOVER writes this section._

### Channels

_HOVER writes this section._

### Granularity

_HOVER writes this section._

### Labels

_HOVER writes this section._

## Events

_HOVER writes this section._

### Bindings

_HOVER writes this section._

### Pointer

_HOVER writes this section._

## Canvas

### Look and device

_CANVAS writes this section._

### Camera

_CANVAS writes this section._

### Image

_CANVAS writes this section._

### Export

_CANVAS writes this section._

### Headless

_CANVAS writes this section._

### Animation

_CANVAS writes this section._

## Loading

_DATA writes this section._

### Formats

_DATA writes this section._

### MolViewSpec

_DATA writes this section._

### Opening files

_DATA writes this section._

## Session

_SESS writes this section._

### Data

### Runtime

### Opening

### Archive

### Snapshots

### Extensions

### MolViewSpec

### v5

## Presets

The `look` feature (`src/features/look/`): `plugin.models.presets`, the registry. A preset is data out: a pure
`build(facts, values)` returns `repr` nodes (components written as queries, with their representations), so it previews,
diffs and tests in Node with no engine. `StructureFacts` (`src/models/look-facts.ts`): counts, polymer gaps, entity
kinds, carbohydrates, a confidence score (ModelCIF's local metric values, a metric declared local, an AlphaFold DB `AF-`
entry), the space group, the size class by the configured thresholds; computed once per version of the structure's node.
The catalog: `auto`, then the ported presets (`empty`, `atomic-detail`, `polymer-cartoon`, `polymer-and-ligand`), then
the engine's wrapped ones, then a `Look.with({ presets })` host's and the composed features' `presets`;
`config.presets.omit` leaves ids out. The minimal spec composes `Look.with({ wrapped: false })` (the pure catalog only).
The hierarchy presets (`default`, `all-models`, `unit-cell`, `supercell`, `crystal-contacts`, `crystal-symmetry`) are a
load's: a hierarchy id on a loaded structure is `struct.preset.not-applicable`.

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
- A dry run (pure presets) answers a `SceneDiff` in one form of id: `<structure>/<component label>` for what goes and
  what comes, and the structures changed.
- The step is labelled "Preset: <title>": a run may name its step (`StructCommandReturn.label`; plugin › Commands ›
  Runner), else the command's title.

### Auto

`auto` is a rule (`choose`), not a build: small, atomic detail with carbohydrate symbols; medium, atomic detail, or
polymer and ligand when residues per polymer gap fall under `config.presets.auto.gapRatio`; large, polymer cartoon; huge
and gigantic, coarse surface, or `auto-lod` for a mesoscale model. A choice not composed falls back to polymer cartoon.
A model with a confidence score is colored by `config.presets.auto.qualityThemeName` when `qualityTheme` is on (and the
theme is composed). `appliedPreset` records `auto`, not its choice.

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
presets' extra representation types (line, carbohydrate) load the same way on first use.

## Themes

`plugin.models.themes` (`src/features/look/themes.ts`): the engine's color theme registry through one shape
(`ThemeInfo`: name, label, category, params, applies, legend, needs). The look registers chain, entity, element and
uniform beside what the representations bring; residue name, sequence, secondary structure and uncertainty load on first
use (`lazy.ts`), listed before by name, label and category (applying, previewing or listing annotations loads them).

- **Applies** per structure, by the provider's `isApplicable`: `all`, `{ some: n }` or `none`. `choices(target)` is a
  form's list (a choice's own `when`): every-structure themes first, then some-structure ones (hidden when
  `config.themes.someApplicable` is `hidden`), none-structure ones absent. ui's params form has no per-choice `when`
  yet: the list is the model's.
- `representation.color-by({ target, theme, params? })`: the target's representations (a node's, the components of the
  same normalized target, or every one for `all`) recolored in one edit, where the theme applies; what it skipped is in
  the message (EC-310); none applying is `struct.theme.not-applicable` (`data.field: 'theme'`).
- **Annotations** (F-ANNOT-1): `annotation.list({ structure })` lists the themes of `config.themes.annotations` that
  apply; `annotation.apply` colors the structure by one.

### Look

The look's defaults (F-LOOK-1: hydrogens, quality, ignore light, material, solid surface, interior, animation, clip,
interactions) are the engine's component options, so the engine's presets read them too. `look.set({ values })` changes
them (checked against their params, `struct.look.bad-value`): a representation on the old default follows, one with its
own value keeps it. An override is read from the representation's params (`looks.overrides(ref)`, F-LOOK-2), never
stored apart. The options are a checkpoint level (`look`): undo restores them. `look.reset` returns to the options at
creation; `look.get` reads them.

### Layers

- A style layer (`color`, `transparency`, `emissive`, `substance`, `clipping`; no size: the engine has none) is a target
  (a query, never atoms: `struct.layer.bad-target`), a value and an optional component scope. A structure's layers are
  kept in order on its cell (`struct:layers:` tag): undo, a checkpoint and a session restore them with the tree.
  `looks.layers(structure)` lists them with their ref (`<structure>/looks/<id>`) and whether the target matches anything
  (EC-313: one that matches nothing stays, marked).
- `representation.color({ target, color })` is a color layer. A layer of the same place (normalized target, scope, kind)
  replaces the old one's value (`config.themes.layers.samePlace`); within a kind later layers win, kinds stack; `clear`
  removes earlier layers of its kind. `add-layer`, `update-layer` (coalesced), `move-layer`, `remove-layer`,
  `clear-layers`: one step each.
- Compiled into the engine's layer cells from bundles, one per representation and kind (tagged `struct:layer-cell`;
  another writer's cells are left alone), each target resolved on the structure's root; only what differs is written.
- **Re-resolution** (`layerReresolution`, a reaction a behavior will own): at the end of every lane run (a commit or a
  group), inside its transaction and step (the runner's `runs.finish`), the structures whose object, representations or
  layers moved since their last compile are compiled again; so a switch or a representation added gets its layers in the
  same undo step. Compiling what is compiled writes nothing; nothing compiles outside a run.
- Past `config.themes.layers.maxPerStructure` layers: `struct.layer.many`, a warning, never a refusal.

### Palette

The scene's palette is a checkpoint level (`palette`), the session's `scene.palette`: `default` (the `many-distinct`
list), `standard` (each theme's own, the earlier Mol\* one), `colorblind` (Okabe-Ito), or a list of colors.
`representation.set-palette` is one commit re-coloring every categorical theme (a theme whose params have the engine's
`palette` choice); a preset's and `color-by`'s categorical themes draw from it. A new scene starts with
`config.themes.palette.default`.

### Previews

`themes.preview(structure, theme)`: the colors a theme gives at most `config.themes.preview.maxElements` elements of the
structure, one every `elementCount / maxElements` in unit order (no index of the elements built), computed headless off
the frame: past `config.themes.preview.budgetMs` it yields before going on. Cached by the node's version, the theme, its
params' hash and the palette (`config.themes.preview.cacheSize`, least recent dropped). A theme that attaches custom
properties, or a structure past `config.preview.maxAtoms`, gives a placeholder, never fetching for a preview (EC-312).
`choices(target)` and `applies` take the structures a `ThemeTarget`'s own `target` touches when it names one.

## Sequence

_SEQ writes this section._

## Markdown

_Its lane writes this section._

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
- **The private network** (localhost, `*.localhost`, `*.local`, a trailing dot dropped, loopback, link-local, RFC 1918,
  shared, benchmarking, multicast and reserved IPv4, unique-local IPv6, and IPv4 inside IPv6: mapped, NAT64, 6to4) is
  refused where the origin's policy says, unless the host is listed, and before any prompt: a file's opener is never
  asked to allow a private address. A relative location is the page's own and is not judged as a host.
- **The manager**: `policyAssetManager(inner, policy, { scope, onRefused })` wraps the `assets` port's manager;
  `resolve` of a URL is judged before the inner manager is asked, and the inner manager is told the grant's credentials,
  redirect rule and `maxBytes` (the stricter of the caller's and the grant's); a read past `timeoutMs` rejects (core's
  `bounded`). Files the person picked pass. `check(location, origin)` answers without reading, so a view disables an
  action before a press.
- **A held asset** is judged by the origin of each read, and served with the net options it was first read with (the
  inner manager refuses held bytes to a read with other credentials or redirect rule): a cell the person loaded re-runs
  with no scope.
- **No body or headers** from `url`, `file` and `link` origins (or none): a file must not make its opener POST or send a
  header. Refused, `location-refused`.
- **The inner manager's errors** are rethrown with their locations redacted (`redactText`), the original as `cause`.
- **Redirects**: a redirect is a new read. A manager that follows by itself cannot re-judge a hop, so the grant says
  `follow` only where no hop could reach what the policy refuses (any host, private network allowed); elsewhere `error`,
  and a network port that follows hop by hop judges each with `checkRedirect`.
- **A refusal is an issue on its source**: inside a read it rejects with `SecurityRefusal` (its `code`, `reason`, and
  the location whole in `detail`); the load that started the read reports it and the rest of the file loads.
- The plugin's own readers (Seq\*'s `AssetReader`, archives) are `policyReader(manager, scope)`: core's reader shape on
  the same manager. Relative locations are not read through it.

### Defaults

Each is `config.security.<host>`, one policy per origin:

|                                 | app                                                 | embedded                              | Node                                                   | tests                                  |
| ------------------------------- | --------------------------------------------------- | ------------------------------------- | ------------------------------------------------------ | -------------------------------------- |
| schemes                         | `https:`, `blob:`, `data:`, relative under the page | the same                              | `file:` under the root; `https:` when hosts are listed | `https:`, `fixture:`, `blob:`, `data:` |
| hosts for `person`, `host`      | any                                                 | any                                   | listed                                                 | those a test names                     |
| hosts for `url`, `file`, `link` | any                                                 | the host's list, else the page's host | listed                                                 | those a test names                     |
| private network                 | refused for `url`, `file`, `link`                   | the same                              | refused unless listed                                  | as the app                             |
| credentials                     | `omit`                                              | `omit`                                | `omit`                                                 | `omit`                                 |
| redirects                       | `follow` (see Policy)                               | `follow`                              | `error`                                                | `error`                                |
| unknown hosts of a file         | `ask`                                               | `refuse`                              | `refuse`                                               | `refuse`                               |
| one read                        | 1 GB, 600 s                                         | 512 MB, 300 s                         | 1 GB, 600 s                                            | 1 GB, 600 s                            |

Tests read through the fixture adapter, which never reaches the network: `fixture:` locations read (a location with no
host is not judged as one), a public host only when a test names it, redirects refused. Why Node lists hosts: a server
fetching what a file names is server-side request forgery. Why any public host in the app: reading public data without
credentials is what the app is for; the harm is reaching what only the opener can.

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
  checked before decoding.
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
| `keymap`   | the `keys` area                                                                         | 16 KB                       |
| `layout`   | the `layout` area                                                                       | 16 KB                       |
| `presets`  | saved looks, by id under an index                                                       | 100 items, 2 MB             |
| `sessions` | sessions kept in the browser, by id under an index (`sessions.enabled`, off by default) | 20 items, 500 MB            |
| `restore`  | the light restore, replaced                                                             | 10 MB                       |

- A value carries its version and time. A reader migrates a known older version (`migrations[store][from]`), items too,
  and drops a newer or unknown one, or one whose migration throws, with one info line (`struct.storage.dropped`), the
  defaults used; a read never rejects for it.
- Preferences are written debounced (`config.persist.debounceMs`, 500), only what differs from the defaults.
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
  headless, never undone (effect `view`). Only Forget everything asks: without `confirm` its check refuses it
  (`invalid`, `field: 'confirm'`); forgetting a preference store by `id` is refused the same way (`field: 'id'`). An
  empty `id` is no id: the whole store. Forgetting `settings`, `keymap` or `layout` resets the running values of their
  areas: what is shown is what is kept.
- `settings.get({ area? })` and `settings.set({ area, values })`: preferences only, never an undo step and never safe. A
  patch is checked deeply by its area's params (`@molstar/ui`'s `checkArgs`: unknown names fail with the allowed keys,
  values out of range with the range); "already so" is `changed: false` and keeps nothing. A kept area that no longer
  fits its params is dropped with one line (`struct.settings.dropped`).

## Extensions

_EXTHOST writes this section._

### Engine hook

### Lazy
