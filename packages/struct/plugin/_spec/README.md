# Struct\* plugin: the specification

`@molstar/struct-plugin`: the headless plugin over the Mol\* plugin engine (`PluginContext` of `@molstar/plugin`). This
spec is the rules the code relies on and why; code comments cite its sections (`plugin › Settle`). The code is the truth
for how. The sections below are the engine's (`src/engine/`); the others join as their areas land.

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

| Port      | Default                                                                                                                                                                                                          |
| --------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `assets`  | a new `DefaultAssetManager` per plugin, disposed with it; a host's manager passed through (`disposeWithPlugin: false` kept); wrapped by the read seam (`AssetReadSeam`, identity until the read policy fills it) |
| `storage` | `memoryStorage()`: in memory for the run, values copied in and out (`structuredClone`)                                                                                                                           |
| `clock`   | `manualClock()`: `now` is `performance.now()`; frame time starts at 0 and moves only by `step(ms)`, which runs the frames asked for before it, once each                                                         |
| `files`   | `bytesFileSink()`: `save` resolves with the file, nothing is written                                                                                                                                             |
| `canvas`  | none; `headlessCanvasHost()` on request, importing `@molstar/plugin-headless` and the native `gl` only when a view attaches                                                                                      |

- **The clock drives the engine's loop** (`EngineLoop`): a frame asked for runs the loop's `tick` at the clock's frame
  time, synchronously, and asks again while the canvas has work or a state animation runs. The engine's own loop (the
  global animation frames) is never started. Why: tests and exports step frames deterministically.

## Errors

- **Engine errors are wrapped at the bridge** (`bridge.run(code, work, message)`, `wrapEngineError`): a coded error with
  the plugin's code and message, the engine's message as `detail`, the original as `cause`; a coded error passes through
  unchanged. An engine error log line is `struct.engine.error`; a cell that failed, `struct.engine.cell-failed`.
- **Cancellation is `aborted`** (`abortedError`), never a failure.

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
- Text a component reads alone: a keyword, `all`, `@<node>`, a MolScript query; other text is the target reader's.
- An empty component is kept (`config.scene.switch.emptyComponents`: `keep`) or removed (`nullIfEmpty`).

### Switches

- **A switch updates the structure cell's params in place** (`structure.set-assembly`, `.set-symmetry`; `.set-model` the
  model cell's index): the structure's id stays, the engine derives what hangs from it again: components re-resolve from
  their targets, representations and their params stay. An assembly without an id is the first one.
- A transform is the structure's conformation decorator, inserted the first time, its matrix written after; reset writes
  the identity. A removal takes the structure's plumbing up to the first ancestor holding anything else.

### Commands

Every command is desired state (EC-9: the same call twice is `changed: false`) and fails by throwing a coded error:
`struct.scene.not-found`, `struct.target.unreadable`, `.unknown-keyword`, `.cannot-combine`, `.no-structure`,
`.not-found`, `struct.component.no-target`, `struct.structure.no-assembly`, `.no-model`, `.no-models`, `.no-symmetry`,
`struct.representation.unknown-type`, `.no-path`, `struct.view.none`, `.not-found`.

| Feature          | Commands                                                                                                                            | Effect        |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------------- | ------------- |
| `data`           | (the formats' engine entries; loads are the loading area's)                                                                         |               |
| `scene`          | `scene.set-visibility`, `scene.describe`                                                                                            | commit / read |
| `structure`      | `structure.set-assembly`, `.set-model`, `.set-symmetry`, `.transform`, `.reset-transform`, `.remove`, `.compute-properties`         | commit        |
| `component`      | `component.add`, `.modify`, `.rename`, `.set-visibility`, `.remove`, `.list`                                                        | commit / read |
| `representation` | `representation.set`, `.update` (a path; a mapped `name` starts from its defaults), `.remove`, `.set-visibility`                    | commit        |
| `camera`         | `camera.frame`, `.reset`, `.back` (its own history, `config.camera.historySize`), `.orient`, `.set-projection`, `.snapshot`, `.set` | view / read   |

Camera commands need a view (`when`); `view` other than `main` is `struct.view.not-found`.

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

## Configuration: scene

| Item                                       | Default                                    |
| ------------------------------------------ | ------------------------------------------ |
| `config.scene.current.rule`                | `named`, `focused`, `selection`, `visible` |
| `config.scene.facts.lazy`                  | true                                       |
| `config.scene.visibilityUndoable`          | true                                       |
| `config.scene.switch.focus`                | `clear`                                    |
| `config.scene.switch.emptyComponents`      | `keep`                                     |
| `config.component.fromSelection.maxRanges` | 1,000                                      |
| `config.component.reresolveOnFrame`        | false                                      |
| `config.properties.autoAttach`             | none                                       |
| `config.camera.historySize`                | 20                                         |
| `config.camera.durationMs`                 | 250                                        |

`config.scene.switch.focus` and `config.component.fromSelection.maxRanges` are read by the selection model (focus on a
switch, components from the selection), `config.component.reresolveOnFrame` by trajectory playback; the scene model
reads the rest.
