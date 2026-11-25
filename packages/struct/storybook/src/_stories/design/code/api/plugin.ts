/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `StructPlugin` over the wrapped engine: the object, its ports, views, settle and lifetime; the testing entry. Follows
// the plugin-context design and the composition design (Ports and options, Tests share one composition).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import type { StructBehaviors } from './behaviors.js';
import type { CanvasLook, ImageRequest, ImageResult, ViewCamera } from './canvas.js';
import type { StructApi, StructCommandManager } from './commands.js';
import type { EventFilter, EventOf, StructEventKind, StructEvents } from './events.js';
import type { StructModels } from './models.js';
import type { IssuesState, RunTaskOptions, TaskContext } from './reporting.js';
import type { AssetPolicy } from './security.js';
import type { StructPluginSpec } from './spec.js';
import type { StructStorage } from './persistence.js';
import type { Target, TargetReader } from './target.js';

/** The engine's own factory shape, passed through unchanged: one manager for the engine, the plugin, Seq* and saves. */
export type AssetManagerProvider = () => {
  manager: AssetManager;
  /** True when omitted; false for a manager shared by several plugins (the host disposes it). */
  disposeWithPlugin?: boolean;
};

/** `options.clock`: time and frames. */
export interface StructClock {
  now(): number;
  requestFrame(fn: (time: number) => void): () => void;
}

/** The plugin's default clock: frames when stepped or when a view asks. */
export interface ManualClock extends StructClock {
  step(ms: number): void;
}

/** `options.files`: saving a file. Default: the bytes returned. */
export interface StructFileSink {
  save(file: { name: string; bytes: Uint8Array; type?: string }): Promise<void>;
}

/** A canvas host: the DOM canvas the viewer mounts, or the headless renderer (Node). */
export interface CanvasHost {
  readonly kind: 'dom' | 'headless';
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
}

export type CanvasHostFactory = (options?: { width?: number; height?: number }) => CanvasHost;

/** What one instance is given: its ports, Node-safe by default. */
export interface StructPluginOptions {
  /** Default: a new `DefaultAssetManager` per plugin, wrapped by the read policy, disposed with the plugin. */
  assets?: AssetManagerProvider;
  /** Default: an in-memory store for the run. */
  storage?: StructStorage;
  /** Default: a manual clock. */
  clock?: StructClock;
  /** Default: the bytes returned. */
  files?: StructFileSink;
  /** Default: none (headless). */
  canvas?: CanvasHostFactory;
  /** The read policy; default the library's. */
  policy?: AssetPolicy;
  /** Namespaces storage; one plugin per key on a page. Default none; the app's `struct-viewer`. */
  persistKey?: string;
}

/** A view on a canvas: one in v6 ('main'), the API plural. */
export interface StructView {
  /** 'main' for the first unless given. */
  readonly id: string;
  /** Also `plugin.models.camera.view(id)`. */
  readonly camera: ViewCamera;
  /** The view's look (in the session); device settings are `models.settings`. */
  readonly canvas: ReadonlyState<CanvasLook>;
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
  pick(x: number, y: number): Target | undefined;
  image(request?: ImageRequest): Promise<ImageResult>;
  dispose(): void;
}

export interface PendingWork {
  kind:
    | 'command'
    | 'engine-update'
    | 'task'
    | 'lazy'
    | 'bridge'
    | 'property'
    | 'focus'
    | 'streaming'
    | 'scheduled'
    | 'derived'
    | 'frame';
  label: string;
}

export interface SettleOptions {
  /** Default `config.settle.timeoutMs` (30,000); `Infinity` waits for ever. */
  timeoutMs?: number;
  /** The caller's cancellation: settle rejects with `aborted`. */
  signal?: AbortSignal;
  /** Wait for frames the plugin asked for too (default `config.settle.frames`). */
  frames?: boolean;
  /** Default 'reject' with `struct.plugin.settle-timeout`; 'resolve' returns the pending work. */
  onTimeout?: 'reject' | 'resolve';
}

export interface SettleResult {
  settled: boolean;
  pending: readonly PendingWork[];
}

/** The one object a host gets. Nothing public returns or accepts the engine. */
export interface StructPlugin {
  readonly spec: StructPluginSpec;
  /** `@molstar/ui`'s `CommandManager`, with `run`: every action is a command. */
  readonly commands: StructCommandManager;
  /** Typed helpers that run the same commands. */
  readonly api: StructApi;
  /** Reactive, read-only from outside. */
  readonly models: StructModels;
  /** What happened; models are what is. */
  readonly events: StructEvents;
  /** Read text into targets, resolve them, print them back (the selection design). */
  readonly targets: TargetReader;
  /** What it does on its own: list, register, update, switch off (the composition design, Behaviors). */
  readonly behaviors: StructBehaviors;
  on<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void, filter?: EventFilter): () => void;
  /** What composition and loading reported. */
  readonly issues: IssuesState;
  settle(options?: SettleOptions): Promise<SettleResult>;
  /**
   * A host's own work as a task (in `models.tasks`, shown and cancelled as a command's; never a history step): a
   * `@molstar/core` `Task`, its runtime context bridged to the task, or a label and an async function.
   */
  runTask<T>(task: Task<T>, options?: RunTaskOptions): Promise<T>;
  runTask<T>(label: string, work: (ctx: TaskContext) => Promise<T>, options?: RunTaskOptions): Promise<T>;
  /** The attached views; one in v6. */
  readonly views: ReadonlyState<readonly StructView[]>;
  /** Before the first load until the engine's attach-after-load lands (`struct.view.attach-after-load`). */
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;
  /** The view, else every view; the scene stays. */
  detachCanvas(view?: StructView | string): void;
  /** Stops what is in flight, then disposes creation backwards, awaiting each feature's disposal. */
  dispose(): Promise<void>;
}

/** Composes the engine spec, makes the engine, registers features and extensions (all or nothing), resolves. */
export declare function createStructPlugin(
  spec: StructPluginSpec,
  options?: StructPluginOptions,
): Promise<StructPlugin>;

/**
 * The headless renderer as a canvas host (the `gl` backend), for images in Node. Imported from
 * `@molstar/struct-plugin/engine/canvas-host`, not the root entry.
 */
export declare function headlessCanvasHost(size?: { width?: number; height?: number }): CanvasHost;

// --- @molstar/struct-plugin/testing ---------------------------------------------------------------------------------

/** The minimal spec plus what a test names, Node-safe ports, fixture assets that never reach the network. */
export declare function testStructPlugin(options?: {
  features?: StructPluginSpec['features'];
  extensions?: StructPluginSpec['extensions'];
  fixtures?: readonly string[];
}): Promise<StructPlugin>;

/** An asset manager over fixtures only. */
export declare function fixtureAssets(...names: string[]): AssetManagerProvider;

/** A clock a test steps. */
export declare function manualClock(): ManualClock;
