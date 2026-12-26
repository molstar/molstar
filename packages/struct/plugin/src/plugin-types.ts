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
import type { StructCommand, StructModels } from './commands/types.js';
import type { StructPluginConfig } from './config.js';
import type { CanvasHost } from '@molstar/engine-headless/canvas-host';
import type { EngineHost } from './engine/host.js';
import type {
  AssetManagerProvider,
  AssetReadSeam,
  StructClock,
  StructMediaPort,
  StructStorage,
} from './engine/ports.js';
import type { SettleOptions, SettleResult } from './engine/settle.js';
import type { CanvasStatus } from './engine/views.js';
import type { StructInput } from './events/input.js';
import type { StructEventStreams } from './events/streams.js';
import type { StructEvents, StructOn } from './events/types.js';
import type { StructExtensions } from './extensions/types.js';
import type { CameraState } from './features/camera/model.js';
import type { CanvasLook } from './features/canvas/look.js';
import type { ImageRequest, ImageResult } from './features/export/plan.js';
import type { RunTask, StructTasks } from './models/tasks.js';
import type { DescribeOptions } from './reporting/describe.js';
import type { StructIssue, StructLog } from './reporting/log.js';
import type { TargetReader } from './selection/types.js';
import type { StructPluginSpec } from './spec.js';
import type { StructValueFn } from './values/value.js';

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
  /**
   * Resolves once what shows now is painted: a run a person starts waits for it, so the press is answered before the
   * work holds the page. Default none: no run waits (headless).
   */
  painted?: () => Promise<void> | undefined;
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
  /**
   * One value of the scene by the name of what has it: `value('density', 'isovalue')`, `value('ligand', 'color')`
   * (plugin › Values). Followed as the scene changes; the same as the panel's own row of it.
   */
  readonly value: StructValueFn;
  /** Read text into targets, resolve them, print them back (plugin › Targets). */
  readonly targets: TargetReader;
  /** What composition and the current open reported. */
  readonly issues: ReadonlyState<readonly StructIssue[]>;
  /** What happened: a read-only stream per kind, beside the models' states (plugin › Events). */
  readonly events: StructEvents;
  /** A listener of one kind with a filter (surface, button, modifiers); returns the unlisten. */
  readonly on: StructOn;
  settle(options?: SettleOptions): Promise<SettleResult>;
  /**
   * What is on, as text: structures, looks, measurements, the selection, what failed (plugin › Reporting › Describing).
   * `{ can: true }`: what there is instead, commands and words; `{ can: 'representation' }`: that of it. Its code is
   * fetched when it is called; never a rejection.
   */
  describe(options?: DescribeOptions): Promise<string>;
  /** The attached views; one in v6. */
  readonly views: ReadonlyState<readonly StructView[]>;
  /**
   * The canvas now: none asked for, being made, attached, or the last one asked for not made (`error` why). A command
   * that needs it, run while it is made, waits for it (plugin › Lifetime, The canvas's making).
   */
  readonly canvas: ReadonlyState<CanvasStatus>;
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;
  /** The view, else every view; the scene stays. One still being made is abandoned: its attach rejects with `aborted`. */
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
  /**
   * Commands registered at once, as an extension's are but with nothing of it loaded: the panels' `view.*` (viewer ›
   * Hosts › Panels alone). The returned function takes them off.
   */
  addCommands(owner: string, commands: readonly StructCommand[]): () => void;
  /** The tasks behind `models.tasks` (the runner's and the bridge's writer). */
  readonly tasks: StructTasks;
}
