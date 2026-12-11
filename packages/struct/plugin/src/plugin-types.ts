/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's types (plugin › Lifecycle): what one instance is given, the view, the one object a host gets, and the
// internals its own modules read. `plugin.ts` creates it and re-exports these.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { BehaviorRegistry } from './behaviors/registry.js';
import type { StructBehaviors } from './behaviors/types.js';
import type { StructApi, StructCommandManager } from './commands/table.js';
import type { CommandRunner } from './commands/runner.js';
import type { MenuHost } from './commands/menu-host.js';
import type { StructModels } from './commands/types.js';
import type { StructPluginConfig } from './config.js';
import type { CanvasHost } from '@molstar/plugin-headless/canvas-host';
import type { EngineHost } from './engine/host.js';
import type {
  AssetManagerProvider,
  AssetReadSeam,
  StructClock,
  StructMediaPort,
  StructStorage,
} from './engine/ports.js';
import type { SettleOptions, SettleResult } from './engine/settle.js';
import type { StructInput } from './events/input.js';
import type { StructEventStreams } from './events/streams.js';
import type { StructEvents, StructOn } from './events/types.js';
import type { StructExtensions } from './extensions/types.js';
import type { CameraState } from './features/camera/model.js';
import type { CanvasLook } from './features/canvas/look.js';
import type { ImageRequest, ImageResult } from './features/export/plan.js';
import type { RunTask, StructTasks } from './models/tasks.js';
import type { StructIssue, StructLog } from './reporting/log.js';
import type { TargetReader } from './selection/types.js';
import type { StructPluginSpec } from './spec.js';

/** What one instance is given: its ports, Node-safe by default (plugin › Ports). */
export interface StructPluginOptions {
  /** Default: a new `DefaultAssetManager` per plugin, disposed with it. */
  assets?: AssetManagerProvider;
  /** Default: a manual clock. */
  clock?: StructClock;
  /** The read policy's seam over the assets port (the security part's). */
  readSeam?: AssetReadSeam;
  /** What is kept between visits. Default: in memory for the run. */
  storage?: StructStorage;
  /** Namespaces storage; one plugin per key on a page. Default none. */
  persistKey?: string;
  /** What plays a description's audio. Default none: `audio.*` is unsupported (headless). */
  media?: StructMediaPort;
}

/** A view on a canvas: one in v6 ('main'), the API plural. */
export interface StructView {
  readonly id: string;
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
  /** Also `plugin.models.camera.view(id)` (the camera feature's). */
  readonly camera: ReadonlyState<CameraState>;
  /** The look: `scene.canvas[id]` in the session, edited by `canvas.set` (the canvas feature's). */
  readonly canvas: ReadonlyState<CanvasLook>;
  /** The one image path (`export.image` for this view): PNG bytes by default; rejects with the run's failure. */
  image(request?: Partial<ImageRequest>): Promise<ImageResult>;
  dispose(): void;
}

/** The one object a host gets. */
export interface StructPlugin {
  readonly spec: StructPluginSpec;
  /** The composed configuration. */
  readonly config: StructPluginConfig;
  /** `@molstar/ui`'s `CommandManager`, its `run` and `group` typed: every action is a command. */
  readonly commands: StructCommandManager;
  /** Typed helpers that run the same commands. */
  readonly api: StructApi;
  /** What it does on its own: list, register, update, switch off (plugin › Behaviors). */
  readonly behaviors: StructBehaviors;
  /** Reactive, read-only from outside. */
  readonly models: StructModels;
  /** Read text into targets, resolve them, print them back (plugin › Targets). */
  readonly targets: TargetReader;
  /** What composition and the current open reported. */
  readonly issues: ReadonlyState<readonly StructIssue[]>;
  /** What happened: a read-only stream per kind, beside the models' states (plugin › Events). */
  readonly events: StructEvents;
  /** A listener of one kind with a filter (surface, button, modifiers); returns the unlisten. */
  readonly on: StructOn;
  settle(options?: SettleOptions): Promise<SettleResult>;
  /** The attached views; one in v6. */
  readonly views: ReadonlyState<readonly StructView[]>;
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;
  /** The view, else every view; the scene stays. */
  detachCanvas(view?: StructView | string): void;
  /**
   * A host's own work as a task (in `models.tasks`, shown and cancelled as a command's; never a history step): a core
   * `Task`, or a label and an async function (plugin › Reporting › Tasks).
   */
  readonly runTask: RunTask;
  /** The extensions (plugin › Extensions): listed with their state, a lazy one loaded, one mounted at run time. */
  readonly extensions: StructExtensions;
  /** Stops what is in flight, then disposes creation backwards, awaiting each feature's disposal. */
  dispose(): Promise<void>;
}

/** The plugin's internals for its own modules and tests (never on the public type). */
export interface StructPluginInternals extends StructPlugin {
  readonly host: EngineHost;
  readonly runner: CommandRunner;
  readonly log: StructLog;
  /** The behaviors and the occurrences they hear (`plugin.events` builds on it). */
  readonly registry: BehaviorRegistry;
  /** The pointer and key input: the viewer forwards its surfaces' gestures and keys here. */
  readonly input: StructInput;
  readonly streams: StructEventStreams;
  /** What the command menu reads (plugin › Commands › Menu): the parts, the formats' slot, the groups. */
  readonly menuHost: MenuHost;
  /** The tasks behind `models.tasks` (the runner's and the bridge's writer). */
  readonly tasks: StructTasks;
}
