/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec (plugin › Composition): features and extensions (one shape), lazy stubs by their declaration, a
// config patch, overrides of parts by id, the engine spec's last word; the default and the minimal spec as fresh
// values a host edits. Each area adds its feature to the lists below at its merge, and the fields its feature declares
// (`formats`, `session`, `targets`, …) to `StructFeature`.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginSpec } from '@molstar/plugin/spec';
import type { CommandGroup } from '@molstar/ui/commands/types';
import { checkArgs } from '@molstar/ui/commands/validate';
import type { AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/plugin/context';
import type { Observable, ReadonlyState } from '@molstar/core/reactive';
import type { EngineCanvasEvent, EngineDataChange } from './engine/bridge.js';
import type { EngineView } from './engine/views.js';
import type { SettleSource } from './engine/settle.js';
import type { CheckpointLevel } from './commands/checkpoint.js';
import type { StructMenuContribution } from './commands/menu-contribution.js';
import type { GeneratedPrefix, GeneratedRegistry } from './commands/menu-generated.js';
import type { RunGuard } from './commands/runner.js';
import type { RunScope, StructCommand, StructCommandContext } from './commands/types.js';
import type { StructCommandManager } from './commands/table.js';
import type { StructPluginConfig, StructPluginConfigPatch } from './config.js';
import type { AssetReadSeam, StructClock, StructStorage } from './engine/ports.js';
import type { FeatureSession } from './session/types.js';
import type { EnginePartEngine } from './engine/spec.js';
import type { PointerHooks } from './events/input.js';
import type { LabelProvider } from './models/hover-labels.js';
import type { ExtensionsPort, StructEngineContext } from './extensions/types.js';
import type { StubSession } from './extensions/session.js';
import { Camera } from './features/camera/index.js';
import { Canvas } from './features/canvas/index.js';
import { Export } from './features/export/index.js';
import { Component } from './features/component/index.js';
import { Core } from './features/core/index.js';
import { Security } from './features/security/index.js';
import { Settings } from './features/settings/index.js';
import { Data } from './features/data/index.js';
import { Look } from './features/look/index.js';
import type { StructPreset } from './features/look/presets.js';
import { Representation } from './features/representation/index.js';
import { Scene } from './features/scene/index.js';
import { Structure } from './features/structure/index.js';
import { Focus } from './features/focus/index.js';
import { Hover } from './features/hover/index.js';
import { Keys } from './features/keys/index.js';
import { Measurement } from './features/measurement/index.js';
import { Selection } from './features/selection/index.js';
import { QueryLanguages } from './selection/languages.js';
import { Snapshots } from './features/snapshots/index.js';
import { Session } from './session/index.js';
import type {
  BehaviorId,
  BehaviorOverride,
  BehaviorParams,
  EventOf,
  StructBehavior,
  StructBehaviors,
  StructEventKind,
} from './behaviors/types.js';
import { DataLoads } from './features/data-loads/index.js';
import { Trajectory } from './features/trajectory/index.js';
import { Mvs } from './features/mvs/index.js';
import type { LoadAction, StructFormat } from './load/types.js';
import { codeMessage } from './reporting/codes.js';
import { codedError } from './reporting/errors.js';
import type { LogContext, StructIssue } from './reporting/log.js';

/**
 * What an extension's `models`, `commands` and `init` see (plugin › Composition): the models, the composed features'
 * settings, the issue log, and, the amendments, the config, the storage port and its key, and the read scope of the run
 * in flight. No engine: an extension reaches it through its `engineHook` (plugin › Extensions › Engine hook).
 */
export interface StructExtensionContext extends StructCommandContext {
  /** The composed features' settings by feature id, each its params' values (the settings model's, once it lands). */
  readonly settings: Readonly<Record<string, Readonly<Record<string, unknown>>>>;
  /** The issue log: what composition, loading and a run report (in the run in flight, if any). */
  report(issue: StructIssue, context?: LogContext): void;
  /** The composed configuration. */
  readonly config: StructPluginConfig;
  /** `options.storage` (plugin › Ports): what is kept between visits; in memory by default. */
  readonly storage: StructStorage;
  /** `options.persistKey`: namespaces what is stored. */
  readonly persistKey?: string;
  /** The read scope of the run in flight (plugin › Commands › Runner). */
  readonly runs: { scope(): RunScope | undefined };
  /** Its own behaviors at run time (owner: the part, gone with the plugin), and the list (plugin › Behaviors). */
  readonly behaviors: Pick<StructBehaviors, 'register' | 'list'>;
}

/**
 * What a feature's `models`, `commands` and `init` see. Built-in features also get the engine (never public), a guard
 * every run passes and the checkpoint's levels (plugin › Commands › Runner; plugin › History › Checkpoint).
 */
export interface StructFeatureContext extends StructExtensionContext {
  /** The internal engine handle: built-in features only. */
  readonly engine: PluginContext;
  readonly runs: {
    guard(guard: RunGuard): () => void;
    scope(): RunScope | undefined;
    /** The assets each run reads through, bound to its scope (the security feature's `forScope`). */
    scopeAssets(provider: (scope: RunScope) => AssetManager): () => void;
    /**
     * Work every lane run (a commit or a group) does after its own, inside its transaction and step (plugin ›
     * Commands › Runner): what a feature keeps derived in the document (style layers' compiled cells). The returned
     * function removes it.
     */
    finish(work: (signal: AbortSignal) => Promise<void>): () => void;
    /** Runs `work` with the lane run's reads judged in a narrower scope (an open's: its file's), never a wider one. */
    narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T>;
    /** Resolves once no lane run or group is open (its transaction applied): what reads the whole document waits. */
    idle(): Promise<void>;
  };
  /**
   * The plugin's commands: what a feature runs on a person's or a link's behalf (a step's on-load links), and how a lane
   * command composes others (a `group` joined by its run's own signal, plugin › Commands).
   */
  readonly commands: StructCommandManager;
  /** A level of the session the checkpoint saves and restores beside the engine's tree. */
  readonly checkpoint: { add(level: CheckpointLevel): () => void };
  /** The bridge's write of each engine update (plugin › Engine bridge): what derived models follow. */
  readonly engineData: ReadonlyState<EngineDataChange>;
  /** A source of the feature's own pending work `settle` waits for (its lazy parts, properties). */
  readonly settle: { add(source: SettleSource): () => void };
  /** The composed built-in features, in order: what the settings part reads the areas from (their `settings`). */
  readonly composed: readonly StructFeature[];
  /** The composition's lazy parts, by their stubs: what the format registry lists before they load. */
  readonly lazy: readonly LazyStructExtension[];
  /** The clock port (plugin › Ports): what playback and transitions step on, never the host's timers. */
  readonly clock: StructClock;
  /** The attached views, the engine's side (plugin › Lifetime, Views): what the canvas and camera follow. */
  readonly views: ReadonlyState<readonly EngineView[]>;
  /** The attached canvas's events (woken, drew, its backend changed): what mirrors the camera once a frame. */
  readonly canvasEvents: Observable<EngineCanvasEvent>;
  /**
   * The occurrences a feature emits (plugin › Behaviors › Events): `loaded`. `emit` queues on the lane: one emitted in
   * a lane run reaches the behaviors once its step is recorded (none when it failed), in a group when the group commits; `wants` first, so an
   * event object is made only when something hears it.
   */
  readonly events: {
    wants(kind: StructEventKind): boolean;
    emit<K extends StructEventKind>(kind: K, event: EventOf<K>): void;
  };
  /** The pointer input (plugin › Events › Pointer): one hover sink registers here (the hover feature's). */
  readonly input: PointerHooks;
  /** Every composed part's label lines, in the composed order (plugin › Interaction › Labels). */
  readonly labels: readonly LabelProvider[];
  /** Its generated commands (plugin › Commands › Generated): made on demand, their ids accepted before (EC-10). */
  readonly generated: GeneratedRegistry;
  /** The extension host (plugin › Extensions): a lazy owner's load (a file, a session kind), the sessions' parts. */
  readonly extensions: ExtensionsPort;
}

/**
 * What a feature's `assets` sees, before the engine exists (plugin › Security › Policy): the config, and the log and
 * the run scope, bound once the runner exists (a read before that is judged with no scope: as `file`).
 */
export interface StructAssetsContext {
  readonly config: StructPluginConfig;
  report(issue: StructIssue): void;
  readonly runs: { scope(): RunScope | undefined };
}

/** A feature's disposal: awaited, in reverse order, by the plugin's `dispose`. */
export type FeatureDisposal = () => void | Promise<void>;

export interface StructFeature {
  /** 'structure', 'selection', 'measurement', 'snapshots', … */
  readonly id: string;
  readonly title: string;
  /** Feature or extension ids that must come first. */
  readonly depends?: readonly string[];
  /** What it needs in the wrapped engine, declared: registered with it and gone with it. */
  readonly engine?: EnginePartEngine;
  /**
   * The read seam over the assets port, made before the engine (built-in features only: the security feature's
   * policy-checking manager). Seams compose in the spec's order, the host's `readSeam` innermost.
   */
  assets?(ctx: StructAssetsContext): AssetReadSeam;
  /** Its `assets` is the read policy: composed outermost, built-in only (the security feature). */
  readonly readPolicy?: boolean;
  /** Joins `plugin.models` (an extension's under `plugin.models.ext[id]`). */
  models?(ctx: StructFeatureContext): Readonly<Record<string, object>>;
  /** Joins `plugin.commands`. */
  commands?(ctx: StructFeatureContext): readonly StructCommand[];
  readonly groups?: readonly CommandGroup[];
  /** A group in `plugin.models.settings`. */
  readonly settings?: PD.Params;
  /** The settings area its `settings` are (default its id): the canvas feature's are the `device` area. */
  readonly settingsArea?: string;
  /** Presets it adds to the registry (plugin › Presets): the look feature reads them from the composed features. */
  readonly presets?: readonly StructPreset[];
  /** What it does on its own, registered by default in this order after every `init` (plugin › Behaviors). */
  readonly behaviors?: readonly StructBehavior<any>[];
  /** Hover label lines it adds to the one registry (plugin › Interaction › Labels). */
  readonly labels?: readonly LabelProvider[];
  /** Wiring, never a reaction (a reaction is a behavior); awaited before creation resolves; returns its disposal. */
  init?(ctx: StructFeatureContext): undefined | FeatureDisposal | Promise<undefined | FeatureDisposal>;
  /** What it brings to the session (plugin › Session): the transformers it builds through, its kinds, v5 translators. */
  readonly session?: FeatureSession;
  /** The formats it reads beside the engine's (plugin › Loading › Formats): `plugin.models.formats` lists them. */
  readonly formats?: readonly StructFormat[];
  /** Its load actions (plugin › Loading › Actions): Home's wells after the built-ins, in composition order. */
  readonly loadActions?: readonly LoadAction[];
  /** Its command menu contributions (plugin › Commands › Menu): field formats, prefixes. */
  readonly menu?: StructMenuContribution;
  /**
   * The prefixes of the commands it generates (plugin › Commands › Generated): `<base>.<kind>` and a key's shape, so an
   * id under one is accepted before anything is made (EC-10); `ctx.generated.register` makes them.
   */
  readonly generated?: readonly GeneratedPrefix[];
}

/**
 * A feature from another package: the same shape, plus a version written in a session's `requires`; it sees the
 * extension's context.
 */
export interface StructExtension extends StructFeature {
  readonly version?: string;
  models?(ctx: StructExtensionContext): Readonly<Record<string, object>>;
  commands?(ctx: StructExtensionContext): readonly StructCommand[];
  init?(ctx: StructExtensionContext): undefined | FeatureDisposal | Promise<undefined | FeatureDisposal>;
  /**
   * The imperative rest of its engine part (plugin › Extensions › Engine hook): run once, at creation or when it loads
   * or mounts; what goes through the registrar, and the function it returns, are undone when it goes.
   */
  engineHook?(ctx: StructEngineContext): undefined | void | (() => void) | Promise<undefined | void | (() => void)>;
}

/** Declared before the code loads: enough to compose, list and bind keys (the extension host loads it). */
export interface LazyStructExtension {
  readonly id: string;
  readonly title: string;
  readonly stub: {
    readonly commands?: readonly Pick<StructCommand, 'id' | 'title' | 'category' | 'group' | 'shortcut' | 'scope'>[];
    /** Registered when it loads; overrides are checked against these. */
    readonly behaviors?: readonly Pick<StructBehavior, 'id' | 'label'>[];
    /** The formats its reader owns: listed `lazy` until it loads (EC-54, EC-57). */
    readonly formats?: readonly StructFormat[];
    /** The prefixes of its generated commands: keys and overrides naming them pass before it loads (EC-10). */
    readonly generated?: readonly GeneratedPrefix[];
    /** Its session kinds and the v5 transformer ids it translates: a session naming one loads it first (EC-140). */
    readonly session?: StubSession;
  };
  load(): Promise<StructExtension>;
  /** Off: a chunk is loaded when used. */
  readonly preload?: boolean;
}

export interface StructPluginSpec {
  /** Ordered; dependencies first (checked). A lazy built-in by its stub. */
  features: (StructFeature | LazyStructExtension)[];
  /** Other packages' features, eager or lazy. */
  extensions?: (StructExtension | LazyStructExtension)[];
  /** `config.<area>.<item>`: a patch over `DefaultStructPluginConfig()`. */
  config?: StructPluginConfigPatch;
  /** By part id (a built-in feature's, `<feature>.command.<command id>`, a behavior's): `null` removes, an object patches. */
  overrides?: StructOverrides;
  /** The last word on the composed engine spec. */
  finalize?(engine: PluginSpec): PluginSpec;
}

/** The built-in features' ids: what `overrides` may name besides commands and behaviors. */
export type BuiltInFeatureId =
  | 'core'
  | 'security'
  | 'settings'
  | 'data'
  | 'data-loads'
  | 'trajectory'
  | 'mvs'
  | 'scene'
  | 'structure'
  | 'component'
  | 'representation'
  | 'camera'
  | 'canvas'
  | 'export'
  | 'query-languages'
  | 'selection'
  | 'focus'
  | 'measurement'
  | 'session'
  | 'snapshots'
  | 'look'
  | 'hover'
  | 'keys';

/**
 * `overrides`, a closed set typed by the ids the composition can have (plugin › Composition › Parts): the behaviors'
 * (the behavior table), the built-in features', the commands'. An unknown key does not compile, and fails creation.
 */
export type StructOverrides = { readonly [K in BehaviorId]?: BehaviorOverride<BehaviorParams<K>> } & {
  readonly [K in BuiltInFeatureId]?: null | Partial<StructFeature>;
} & { readonly [K in `${string}.command.${string}`]?: null | Partial<StructCommand> };

/** A built-in feature, narrowed by its own options (its PD params, checked). */
export interface BuiltInFeature<O extends object = object> extends StructFeature {
  with(options: O): StructFeature;
}

export function isLazy(part: StructFeature | LazyStructExtension): part is LazyStructExtension {
  return 'stub' in part && typeof (part as LazyStructExtension).load === 'function';
}

/** Marks a stub as lazy in a composition's list (the app's `lazy(stub)`). */
export function lazy(stub: LazyStructExtension): LazyStructExtension {
  return stub;
}

/**
 * A built-in feature with options: `with(options)` checks them against `params` (an unknown key, a value of another
 * kind: `struct.compose.invalid-options`) and returns the feature `narrow` makes of them.
 */
export function featureWithOptions<O extends object>(
  feature: StructFeature,
  params: PD.Params,
  narrow: (feature: StructFeature, options: O) => StructFeature,
): BuiltInFeature<O> {
  return {
    ...feature,
    with(options: O) {
      const problem = checkArgs(params, options);
      if (problem) {
        const code = 'struct.compose.invalid-options';
        throw codedError(code, codeMessage(code, { id: feature.id, problem: problem.message }), undefined, undefined, {
          field: problem.field,
          allowed: problem.allowed,
        });
      }
      return narrow(feature, options);
    },
  };
}

/** Everything built in. The areas' features join this list at their merges. */
export function DefaultStructPluginSpec(): StructPluginSpec {
  return {
    features: [
      Core,
      Security,
      Settings,
      Data,
      Scene,
      Structure,
      Component,
      Representation,
      Canvas,
      Camera,
      Export,
      QueryLanguages,
      Selection,
      Focus,
      Measurement,
      Session,
      Snapshots,
      Look,
      DataLoads,
      Trajectory,
      Mvs,
      Hover,
      Keys,
    ],
    extensions: [],
  };
}

/** What loads and draws a structure with nothing optional. The areas' minimal features join it at their merges. */
export function MinimalStructPluginSpec(): StructPluginSpec {
  // the read policy wraps the assets port and the settings are always there (plugin › Composition, Built-in features)
  return {
    features: [
      Core,
      Security,
      Settings,
      Data,
      Scene,
      Structure,
      Component,
      Representation,
      Canvas,
      Camera,
      Export,
      Session,
      Snapshots,
      Look.with({ wrapped: false }),
      DataLoads,
    ],
  };
}

export { Core, Focus, Hover, Keys, Measurement, QueryLanguages, Security, Selection, Settings };
export { DataLoads, Mvs, Trajectory };
