/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec: features and extensions (one shape), lazy stubs, the engine's two routes (`engine`, `engineHook`),
// the default and the minimal spec, the built-in features. Follows the composition design (with the plugin-context design,
// Guardrail 1, and the extensions design, Two entries).

import type { ReactiveModel } from '@molstar/core/reactive';
import type { StateTransformer } from '@molstar/core/state';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandGroup } from '@molstar/ui/commands/types';
import type { StructCommand, StructCommandContext } from './commands.js';
import type { StructPluginConfigPatch } from './config.js';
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
import type { StructIssue } from './reporting.js';
import type { SessionKind, V5Translator } from './session.js';
import type { QueryLanguageEntry, TargetKeyword } from './target.js';

/** What a feature's `models`, `commands` and `init` see. Built-in features also get the engine (never public). */
export interface StructFeatureContext extends StructCommandContext {
  readonly settings: Readonly<Record<string, unknown>>;
  /** The issue log: what composition and loading report. */
  report(issue: StructIssue): void;
  /** The internal engine handle: built-in features only. */
  readonly engine: EnginePluginContext;
}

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
  /** Joins `plugin.models` (an extension's under `plugin.models.ext[id]`). */
  models?(ctx: StructFeatureContext): Record<string, ReactiveModel>;
  /** Joins `plugin.commands`. */
  commands?(ctx: StructFeatureContext): StructCommand[];
  groups?: readonly CommandGroup[];
  /** A group in `plugin.models.settings`. */
  settings?: PD.Params;
  /** The levels and node kinds it owns. */
  session?: { kinds?: readonly SessionKind[]; translate?: readonly V5Translator[] };
  /** File extensions and sniffers it reads (load, drop). */
  formats?: readonly StructFormat[];
  presets?: readonly StructPreset[];
  /** The transformers it brings, listed: the session language is generated from them. */
  transformers?: readonly StateTransformer[];
  targets?: { languages?: readonly QueryLanguageEntry[]; keywords?: readonly TargetKeyword[] };
  /** Hover label lines. */
  labels?: readonly LabelProvider[];
  /** Its events under `plugin.events.ext[id]`. */
  events?: Readonly<Record<string, EventDeclaration>>;
  /** Custom properties it attaches on demand. */
  properties?: readonly CustomPropertyEntry[];
  /** Wiring; returns its disposal. */
  init?(ctx: StructFeatureContext): undefined | (() => void);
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

/** A feature from another package: the same shape, plus a version, the imperative hook and description links. */
export interface StructExtension extends StructFeature {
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
  /** By part id: null removes, an object patches. */
  overrides?: Readonly<Record<string, null | object>>;
  /** The last word on the composed engine spec. */
  finalize?(engine: EnginePluginSpec): EnginePluginSpec;
}

/** A built-in feature, narrowed by its own options (its PD params, checked). */
export interface BuiltInFeature<O extends object = object> extends StructFeature {
  with(options: O): StructFeature;
}

export declare function DefaultStructPluginSpec(): StructPluginSpec;
/** mmCIF and BinaryCIF, two presets, MolScript targets; no extension, no sequence, no snapshots, no measurements. */
export declare function MinimalStructPluginSpec(): StructPluginSpec;

// The built-in features: each its own export, so a host imports only what it composes.
/** Always: context, commands, history, log, tasks, settings, the session, the target reader. */
export declare const Core: StructFeature;
export declare const Data: BuiltInFeature<{
  formats?: readonly StructFormat[];
  sources?: readonly ('url' | 'data' | 'entry' | 'files')[];
}>;
export declare const Scene: StructFeature;
export declare const Structure: BuiltInFeature<{ presets?: readonly StructPreset[] }>;
export declare const Component: StructFeature;
export declare const Representation: BuiltInFeature<{ types?: readonly string[] }>;
export declare const Look: StructFeature;
export declare const Annotation: StructFeature;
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
