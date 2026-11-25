/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shapes the scene's features are written against: structurally the plugin spec's `StructFeature`,
// `StructCommand` and their contexts (plugin › Composition), narrowed to what these features use. The composition
// passes its own context; these features read only what is named here.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { EngineDataChange } from '../engine/bridge.js';
import type { EnginePartEngine } from '../engine/spec.js';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { StructPropertiesModel } from './scene-properties.js';
import type { SceneConfig } from './scene-config.js';
import type { StructSceneModel } from './scene.js';
import type { SceneIssue } from './scene-types.js';

export type CommandEffect = 'commit' | 'view' | 'transient' | 'read' | 'output' | 'history';

/** `@molstar/ui`'s `CommandResult`: `changed: false` is never a history step (EC-9). */
export interface SceneCommandResult<R = unknown> {
  message?: string;
  detail?: string;
  ops?: string;
  undoable?: boolean;
  changed?: boolean;
  data?: R;
}

/** A run's options (`@molstar/ui`'s `CommandRunOptions`). */
export interface SceneRunOptions {
  signal?: AbortSignal;
  dryRun?: boolean;
  origin?: string;
  gesture?: string;
  onProgress?(p: { current: number; max: number; label?: string }): void;
}

/** The models these features make and read (`plugin.models.scene`, `plugin.models.properties`). */
export interface SceneModels {
  readonly scene: StructSceneModel;
  readonly properties: StructPropertiesModel;
}

/** What a command's `run`, `when` and `params` see. */
export interface SceneCommandContext {
  readonly models: SceneModels;
}

/** A Struct* command (`StructCommand`): fails by throwing a coded error. */
export interface SceneCommand<P extends object = any, R = unknown> {
  readonly id: string;
  readonly title: string;
  readonly category: string;
  readonly effect: CommandEffect;
  readonly reshapesScene?: boolean;
  readonly safe?: boolean;
  readonly view?: boolean;
  readonly coalesce?: string;
  readonly cancellable?: boolean;
  when?(ctx: SceneCommandContext): true | string;
  params?(ctx: SceneCommandContext, values: Record<string, unknown>): PD.Params;
  run(args: P, ctx: SceneCommandContext, signal: AbortSignal, options: SceneRunOptions): Promise<SceneCommandResult<R>>;
}

/** What a feature's `models`, `commands` and `init` see; built-in features get the engine and the bridge. */
export interface SceneFeatureContext extends SceneCommandContext {
  /** The internal engine handle: built-in features only. */
  readonly engine: PluginContext;
  /** The bridge's write of each engine update (plugin › Engine bridge). */
  readonly data: ReadonlyState<EngineDataChange>;
  readonly config: SceneConfig;
  report(issue: SceneIssue): void;
}

/** A feature (`StructFeature`), as these define it. */
export interface SceneFeature {
  readonly id: string;
  readonly title: string;
  readonly depends?: readonly string[];
  readonly engine?: EnginePartEngine;
  models?(ctx: SceneFeatureContext): Partial<SceneModels>;
  commands?(ctx: SceneFeatureContext): SceneCommand[];
  init?(ctx: SceneFeatureContext): undefined | (() => void);
}

/** An optional param (absent keeps what is there), typed as the param it wraps so it fits `PD.Params`. */
export function optional<P extends PD.Any>(p: P): P {
  return PD.Optional(p as PD.Base<unknown>) as unknown as P;
}
