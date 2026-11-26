/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec: features and extensions (one shape), lazy stubs, the engine's two routes (`engine`, `engineHook`),
// the default and the minimal spec, the built-in features, the behaviors each registers and the overrides typed by id.
// Follows the composition design (with the plugin-context design, Guardrail 1, the extensions design, Two entries, and
// the composition design's Behaviors).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StateTransformer } from '@molstar/core/state';
import type { AssetManager } from '@molstar/core/util/assets';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandGroup } from '@molstar/ui/commands/types';
import type { BehaviorId, BehaviorParams, StructBehavior, StructBehaviors } from './behaviors.js';
import type { RunScope, StructCommand, StructCommandContext, StructCommandManager } from './commands.js';
import type { StructPluginConfig, StructPluginConfigPatch } from './config.js';
import type {
  CustomPropertyEntry,
  EngineBehavior,
  EngineConfigItem,
  EnginePluginContext,
  EnginePluginSpec,
  MvsLoadingExtension,
  PluginRegistryEntry,
} from './engine.js';
import type { EventDeclaration } from './events.js';
import type { StructFormat } from './formats.js';
import type { LabelProvider } from './interaction.js';
import type { LinkContribution } from './markdown.js';
import type { StructModels } from './models.js';
import type { StructPreset } from './presets.js';
import type { StructStorage } from './persistence.js';
import type { LogContext, StructIssue } from './reporting.js';
import type { StructOrigin } from './security.js';
import type { SessionKind, V5Translator } from './session.js';
import type { QueryLanguageEntry, TargetKeyword } from './target.js';

/**
 * What an extension's `models`, `commands` and `init` see: the models, the composed features' settings, the issue log,
 * the configuration, the storage port and its key, and the read scope of the run in flight. No engine: an extension
 * reaches it through its `engineHook`.
 */
export interface StructExtensionContext extends StructCommandContext {
  /** The composed features' settings by feature id, each its params' values. */
  readonly settings: Readonly<Record<string, Readonly<Record<string, unknown>>>>;
  /** The issue log: what composition, loading and a run report (in the run in flight, if any). */
  report(issue: StructIssue, context?: LogContext): void;
  /** The composed configuration. */
  readonly config: StructPluginConfig;
  /** `options.storage`: what is kept between visits; in memory by default. */
  readonly storage: StructStorage;
  /** `options.persistKey`: namespaces what is stored. */
  readonly persistKey?: string;
  /** The read scope of the run in flight. */
  readonly runs: { scope(): RunScope | undefined };
  /** Its own behaviors at run time (owner the extension, unregistered with it); the rest of `plugin.behaviors` to read. */
  readonly behaviors: Pick<StructBehaviors, 'register' | 'list'>;
}

/**
 * What a built-in feature's `models`, `commands` and `init` see: the extension's context, and also the engine (never
 * public), a guard every run passes and the checkpoint's levels. Built-in features only.
 */
export interface StructFeatureContext extends StructExtensionContext {
  /** The internal engine handle: built-in features only. */
  readonly engine: EnginePluginContext;
  readonly runs: {
    guard(guard: RunGuard): () => void;
    scope(): RunScope | undefined;
    /** The assets each run reads through, bound to its scope (the security feature's `forScope`). */
    scopeAssets(provider: (scope: RunScope) => AssetManager): () => void;
    /**
     * Work every lane run (a commit or a group) does after its own, inside its transaction and step: what a feature
     * keeps derived in the document (style layers' compiled cells). The returned function removes it.
     */
    finish(work: (signal: AbortSignal) => Promise<void>): () => void;
    /** Runs `work` with the lane run's reads judged in a narrower scope (an open's: its file's), never a wider one. */
    narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T>;
  };
  /**
   * The plugin's commands: what a feature runs on a person's or a link's behalf (a step's on-load links), and how a
   * lane command composes others (a `group` joined by its run's own signal). Built-in features only.
   */
  readonly commands: StructCommandManager;
  /** A level of the session the checkpoint saves and restores beside the engine's tree. */
  readonly checkpoint: { add(level: CheckpointLevel): () => void };
  /** The bridge's write of each engine update: what derived models follow. Built-in features only. */
  readonly engineData: ReadonlyState<EngineDataChange>;
  /** A source of the feature's own pending work `settle` waits for (its lazy parts, properties). Built-in features only. */
  readonly settle: { add(source: SettleSource): () => void };
  /** The composed built-in features, in order: what the settings part reads the areas from (their `settings`). */
  readonly composed: readonly StructFeature[];
}

/** What a change of the engine's data tree wrote, once per update. */
export interface EngineDataChange {
  /** Counts the writes, from 0 (nothing yet). */
  readonly revision: number;
  /** Refs of cells made or changed. */
  readonly changed: readonly string[];
  /** Refs of cells removed. */
  readonly removed: readonly string[];
}

/** A source of pending work: what `settle` waits for. */
export interface SettleSource {
  collect(out: { kind: string; label: string }[], frames: boolean): void;
  drive?(frames: boolean): void;
  /** Told when what it collects may have changed; returns the unlisten. */
  onChange?(fn: () => void): () => void;
}

/**
 * What a feature's `assets` sees, before the engine exists: the config, the issue log and the run scope (the log and
 * the scope are bound once the runner exists; a read before that is judged with no scope: as `file`).
 */
export interface StructAssetsContext {
  readonly config: StructPluginConfig;
  report(issue: StructIssue): void;
  readonly runs: { scope(): RunScope | undefined };
}

/** A check every run passes before it starts (built-in features only); it throws a coded error to refuse. */
export type RunGuard = (run: { command: string; origin: StructOrigin }) => void | Promise<void>;

/** A level of the session the checkpoint saves and restores. */
export interface CheckpointLevel {
  readonly id: string;
  capture(): unknown;
  restore(state: unknown): void;
}

/** A feature's disposal: awaited, in reverse order, by the plugin's `dispose`. */
export type FeatureDisposal = () => void | Promise<void>;

/** What a feature needs in the wrapped engine, declared: registered and unregistered by the plugin. */
export interface EngineEntries {
  /** Formats, transforms, representations, themes, presets, custom properties. */
  registry?: readonly PluginRegistryEntry[];
  behaviors?: readonly EngineBehavior[];
  config?: readonly (readonly [EngineConfigItem, unknown])[];
}

export interface StructFeature {
  /** 'structure', 'selection', 'measurement', 'snapshots', … */
  id: string;
  title: string;
  /** Feature or extension ids that must come first. */
  depends?: readonly string[];
  engine?: EngineEntries;
  /**
   * The read seam over the assets port, made before the engine (built-in features only: the security feature's
   * policy-checking manager). Seams compose in the spec's order, the host's `readSeam` innermost.
   */
  assets?(ctx: StructAssetsContext): (manager: AssetManager) => AssetManager;
  /** Its `assets` is the read policy: composed outermost, built-in only (the security feature). */
  readonly readPolicy?: boolean;
  /** Joins `plugin.models` (an extension's under `plugin.models.ext[id]`). */
  models?(ctx: StructFeatureContext): Readonly<Record<string, object>>;
  /** Joins `plugin.commands`. */
  commands?(ctx: StructFeatureContext): StructCommand[];
  groups?: readonly CommandGroup[];
  /** A group in `plugin.models.settings`. */
  settings?: PD.Params;
  /**
   * What it brings to the session: the transformers it builds through (listed: the session language is generated from
   * them), the node kinds it owns, its v5 translators.
   */
  session?: {
    transformers?: readonly StateTransformer[];
    kinds?: readonly SessionKind[];
    translate?: readonly V5Translator[];
  };
  /** File extensions and sniffers it reads (load, drop). */
  formats?: readonly StructFormat[];
  presets?: readonly StructPreset[];
  targets?: { languages?: readonly QueryLanguageEntry[]; keywords?: readonly TargetKeyword[] };
  /** Hover label lines. */
  labels?: readonly LabelProvider[];
  /** Its events under `plugin.events.ext[id]`. */
  events?: Readonly<Record<string, EventDeclaration>>;
  /** Custom properties it attaches on demand. */
  properties?: readonly CustomPropertyEntry[];
  /** What it does on its own, registered by default in this order (the composition design, Behaviors). */
  behaviors?: readonly StructBehavior[];
  /** Wiring (settle sources, run guards, checkpoint levels), never a reaction; awaited; returns its disposal. */
  init?(ctx: StructFeatureContext): undefined | FeatureDisposal | Promise<undefined | FeatureDisposal>;
}

/** The registrar of `engineHook`: what it registers is undone when the extension is unloaded. */
export interface EngineRegistrar {
  mvsExtension(extension: MvsLoadingExtension): void;
  registryEntry(entry: PluginRegistryEntry): void;
  behavior(behavior: EngineBehavior): void;
  /** Anything else with its undo. */
  add(dispose: () => void): void;
}

/** What `engineHook` gets: the engine and a registrar. */
export interface StructEngineContext {
  readonly engine: EnginePluginContext;
  readonly registrar: EngineRegistrar;
  readonly models: StructModels;
}

/**
 * A feature from another package: the same shape, plus a version, the imperative hook and description links; its
 * `models`, `commands` and `init` see the extension's context (no engine).
 */
export interface StructExtension extends StructFeature {
  models?(ctx: StructExtensionContext): Readonly<Record<string, object>>;
  commands?(ctx: StructExtensionContext): StructCommand[];
  init?(ctx: StructExtensionContext): undefined | FeatureDisposal | Promise<undefined | FeatureDisposal>;
  /** Written in a session's `requires`. */
  version?: string;
  /** For what has no declarative form (MolViewSpec extensions, format providers with custom wiring). */
  engineHook?(ctx: StructEngineContext): undefined | (() => void);
  /** Description links mapped to its commands. */
  links?: readonly LinkContribution[];
}

/** Declared before the code loads: enough to compose, list, bind keys and route files. */
export interface LazyStructExtension {
  id: string;
  title: string;
  stub: {
    commands?: readonly Pick<StructCommand, 'id' | 'title' | 'category' | 'group' | 'shortcut' | 'scope'>[];
    owns?: {
      formats?: readonly string[];
      fileExtensions?: readonly string[];
      sniff?(head: Uint8Array): boolean;
      sessionKinds?: readonly string[];
      transformers?: readonly string[];
    };
    /** Registered when it loads; overrides naming them are checked against these. */
    behaviors?: readonly Pick<StructBehavior, 'id' | 'label'>[];
  };
  load(): Promise<StructExtension>;
  /** Off: a chunk is loaded when used. */
  preload?: boolean;
}

/** Marks a stub as lazy in a composition's list (the app's `lazy(stub)`). */
export declare function lazy(stub: LazyStructExtension): LazyStructExtension;

export interface StructPluginSpec {
  /** Ordered; dependencies first (checked). A lazy built-in (the sequence feature) by its stub. */
  features: (StructFeature | LazyStructExtension)[];
  /** Other packages' features, eager or lazy. */
  extensions?: (StructExtension | LazyStructExtension)[];
  /** `config.<area>.<item>`: a patch over `DefaultStructPluginConfig()`. */
  config?: StructPluginConfigPatch;
  /** By part id: null removes, an object patches, a behavior with the same id replaces; an unknown id does not compile. */
  overrides?: StructOverrides;
  /** The last word on the composed engine spec. */
  finalize?(engine: EnginePluginSpec): EnginePluginSpec;
}

/** The built-in features' ids: what `overrides` removes or patches by feature (a host's own is left out by not listing it). */
export type BuiltInFeatureId =
  | 'core'
  | 'security'
  | 'settings'
  | 'query-languages'
  | 'data'
  | 'scene'
  | 'structure'
  | 'component'
  | 'representation'
  | 'look'
  | 'annotation'
  | 'selection'
  | 'focus'
  | 'camera'
  | 'measurement'
  | 'superposition'
  | 'trajectory'
  | 'volume'
  | 'particles'
  | 'shape'
  | 'state-tree'
  | 'clipping'
  | 'move'
  | 'animation'
  | 'snapshots'
  | 'export'
  | 'sequence'
  | 'mvs'
  | 'remote-states';

/**
 * A behavior's override: `null` removes it, a behavior with the same id replaces it (its params' type kept), a patch
 * changes its defaults (the person's kept preference applies over them).
 */
export type BehaviorOverride<P extends object> =
  | null
  | StructBehavior<P>
  | { readonly enabled?: boolean; readonly params?: Partial<P> };

/** `overrides`, typed by the ids the composition can have: behaviors (the behavior table), built-in features, commands. */
export type StructOverrides = { readonly [K in BehaviorId]?: BehaviorOverride<BehaviorParams<K>> } & {
  readonly [K in BuiltInFeatureId]?: null | Partial<StructFeature>;
} & { readonly [K in `${string}.command.${string}`]?: null | Partial<StructCommand> };

/** A built-in feature, narrowed by its own options (its PD params, checked). */
export interface BuiltInFeature<O extends object = object> extends StructFeature {
  with(options: O): StructFeature;
}

export declare function DefaultStructPluginSpec(): StructPluginSpec;
/**
 * Core, Security, Settings, Session, Data, Scene, Structure, Component, Representation, Camera: mmCIF and BinaryCIF,
 * two presets, MolScript targets; no extension, no sequence, no snapshots, no measurements.
 */
export declare function MinimalStructPluginSpec(): StructPluginSpec;
// (`Look.with({ wrapped: false })` stands in the minimal spec's list.)

// The built-in features: each its own export, so a host imports only what it composes.
/** Always: context, commands, history, log, tasks, the target reader. */
export declare const Core: StructFeature;
/** After Core: `session.save`, `session.open`, `session.clear`, `plugin.models.session`. */
export declare const Session: StructFeature;
/** Always, after Core: the read policy wrapping the assets port, each read judged by its origin. */
export declare const Security: StructFeature;
/** Always, after Security: `plugin.models.settings`, the composed features' settings. */
export declare const Settings: StructFeature;
export declare const Data: BuiltInFeature<{
  formats?: readonly StructFormat[];
  sources?: readonly ('url' | 'data' | 'entry' | 'files')[];
}>;
export declare const Scene: StructFeature;
export declare const Structure: BuiltInFeature<{ presets?: readonly StructPreset[] }>;
export declare const Component: StructFeature;
export declare const Representation: BuiltInFeature<{ types?: readonly string[] }>;
/** `wrapped: false`: the ported, pure catalog only, no engine preset (the minimal spec); `presets` beside the catalog's. */
export declare const Look: BuiltInFeature<{ wrapped?: boolean; presets?: readonly StructPreset[] }>;
export declare const Annotation: StructFeature;
/** PyMOL, VMD and Jmol (`targets.languages`): the default spec's; a minimal plugin reads MolScript only. */
export declare const QueryLanguages: StructFeature;
export declare const Selection: StructFeature;
export declare const Focus: StructFeature;
export declare const Camera: StructFeature;
export declare const Measurement: StructFeature;
export declare const Superposition: StructFeature;
export declare const Trajectory: StructFeature;
export declare const Volume: StructFeature;
export declare const Particles: StructFeature;
export declare const Shape: StructFeature;
export declare const StateTree: StructFeature;
export declare const Clipping: StructFeature;
export declare const Move: StructFeature;
export declare const Animation: StructFeature;
export declare const Snapshots: StructFeature;
export declare const Export: StructFeature;
export declare const Mvs: StructFeature;
/** Seq*, lazy. */
export declare const LazySequence: LazyStructExtension;
/** Opt-in. */
export declare const RemoteStates: StructFeature;

export declare const MmcifFormat: StructFormat;
export declare const BcifFormat: StructFormat;
export declare const CartoonPreset: StructPreset;
export declare const BallAndStickPreset: StructPreset;
