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
