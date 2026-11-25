/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Behaviors: what the plugin does on its own, each a trigger (an event, a state, a gesture, a key) wired to an effect
// (a command), with params; registered, updated and unregistered at run time, listed, switched off and replaced by id.
// Follows the composition design (Behaviors), with the events design (triggers, delivery) and the commands design
// (`behavior.*`).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommandManager } from './commands.js';
import type { EventOf, ModifierKeys, StructEventKind } from './events.js';
import type { InteractionSurface } from './interaction.js';
import type { StructModels } from './models.js';
import type { StructIssue, StructResult } from './reporting.js';
import type { Target } from './target.js';

/** What a behavior listens to, declared: listed ("Runs on: a load") and the only streams its context opens. */
export type BehaviorTrigger =
  /** An occurrence of `plugin.events`, or an extension's (`ext.<id>.<event>`). */
  | { readonly event: StructEventKind | `ext.${string}.${string}` }
  /** A state of a model: runs once at register with its current value, then on each change. */
  | { readonly state: keyof StructModels }
  /** A pointer gesture before its event: `<surface>.<gesture>`, `*.click`, `*`. */
  | { readonly gesture: string }
  /** A key in a keymap scope: `global`, `canvas`, `panel:<tab>`, `*`. */
  | { readonly key: string };

/** A pointer gesture as the behaviors get it, before its event (which then names the command that ran). */
export interface GestureInput {
  surface: InteractionSurface;
  gesture: 'click' | 'dblclick' | 'drag-start' | 'drag' | 'drag-end';
  target: Target | undefined;
  viewId?: string;
  modifiers: ModifierKeys;
  button: number;
}

/** A key as the behaviors get it: the chord as text (`mod+z`) and the scope that received it. */
export interface KeyInput {
  key: string;
  modifiers: ModifierKeys;
  scope: string;
}

/**
 * What `register` gets: the models (read-only), the declared triggers to open, commands to run with the trigger's
 * origin, the issue log. The plugin owns every subscription: `unregister` ends them, a throw is caught.
 */
export interface StructBehaviorContext {
  readonly id: string;
  readonly models: StructModels;
  /** Aborted by `unregister`: its runs in flight end `aborted`. */
  readonly signal: AbortSignal;
  /** A declared event, built-in or an extension's (`ext.<id>.<event>`). */
  event<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void): void;
  event(kind: `ext.${string}.${string}`, fn: (e: unknown) => void): void;
  /** A declared model; `select` reads a state within it. */
  state<T>(model: keyof StructModels, select: (models: StructModels) => ReadonlyState<T>, fn: (value: T) => void): void;
  /** A declared gesture pattern (the plugin filters by it); returns the command it started when it took the gesture. */
  gesture(pattern: string, fn: (g: GestureInput) => string | undefined): void;
  /** A declared key scope (the plugin filters by it); returns the command it started when it took the key. */
  key(scope: string, fn: (k: KeyInput) => string | undefined): void;
  /**
   * Its effects: commands, with the trigger's origin (a gesture's and a key's `person`; a run's own; a state's, the run
   * that changed it, `host` outside any run) and the chain's depth in the run's scope.
   */
  readonly run: StructCommandManager['run'];
  readonly group: StructCommandManager['group'];
  report(issue: StructIssue): void;
}

/** What `register` returns. */
export interface BehaviorHandle<P extends object = object> {
  /** New params while registered, checked by the plugin before. */
  update(params: P): void;
  unregister(): void;
}

/** A behavior: a runtime unit wiring declared triggers to commands, with params. */
export interface StructBehavior<P extends object = object> {
  /** `<owner>.behavior.<name>`: one namespace with features and commands. */
  readonly id: string;
  /** The Settings row and the log's name for it. */
  readonly label: string;
  readonly description?: string;
  /** Each with its default: the Settings form; an update is checked against them. */
  readonly params: PD.For<P>;
  /** Its default on/off; on when omitted. */
  readonly enabled?: boolean;
  readonly triggers: readonly BehaviorTrigger[];
  /** What it does per trigger, for Help (`canvas.click` in Interact: Focus); a replacement gives its own. */
  explain?(params: P): readonly { trigger: string; label: string }[];
  register(ctx: StructBehaviorContext, params: P): BehaviorHandle<P>;
}

/** A row of `plugin.models.behaviors`. */
export interface BehaviorInfo {
  readonly id: string;
  readonly label: string;
  readonly description?: string;
  /** The feature or extension that registered it, `host` for a host's. */
  readonly owner: string;
  readonly triggers: readonly BehaviorTrigger[];
  readonly enabled: boolean;
  readonly params: object;
  /** The composition's, under the host's layer and the person's (kept) one; `behavior.reset` drops the person's. */
  readonly defaults: { readonly enabled: boolean; readonly params: object };
  /** `failed`: it threw and was unregistered; on again registers it. */
  readonly state: 'on' | 'off' | 'failed';
  readonly issue?: StructIssue;
  readonly last?: { readonly command: string; readonly outcome: StructResult };
}

/** `plugin.models.behaviors`: the registered behaviors, in registration order. */
export type BehaviorsModel = ReadonlyState<readonly BehaviorInfo[]>;

/**
 * The behaviors' params by id. Extended per owner with `declare module` (as the command table): an extension adds its
 * behaviors' ids, so overrides and `update` are typed by them.
 */
export interface StructBehaviorTable {
  /** On: a load that did not set the camera itself runs `camera.frame`. */
  'camera.behavior.frame-on-load': { when: 'first-load' | 'every-load' };
  /** Off: each structure a load made runs `structure.compute-properties`. */
  'scene.behavior.properties-on-load': { properties: readonly string[] };
  /** Off: after an assembly, model or symmetry switch, `focus.set` with the cleared focus's target, re-resolved. */
  'focus.behavior.on-switch': Record<never, never>;
  /** On: each view's camera, at most once a frame, runs `particles.stream-tiles`. */
  'particles.behavior.tiles-follow-camera': Record<never, never>;
  /** Off: the UI theme runs `canvas.set` of the background (a commit). */
  'look.behavior.background-follows-ui': { light: string; dark: string };
  /** Off: a snapshot step applied runs `audio.stop`. */
  'snapshots.behavior.stop-audio-on-step': Record<never, never>;
  /** On: a person's load runs `annotation.offer` per structure. */
  'annotation.behavior.offer-on-load': Record<never, never>;
  /** Off (the app's `?restore` on): each history step runs `session.keep-light` (safe). */
  'core.behavior.keep-light': Record<never, never>;
  /** On: each pointer gesture, on every surface, runs the table's command. */
  'core.behavior.pointer-bindings': { table: Bindings };
  /** On: each key, in the nearest scope, runs the keymap's command. */
  'core.behavior.keys': { table: KeyTable };
}

/** The gesture bindings: `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` to do nothing. */
export type Bindings = Readonly<Record<string, string | null>>;

/** The keys over the commands' `shortcut`s: a command id → a key, a list of keys, `null` for none. */
export type KeyTable = Readonly<Record<string, string | readonly string[] | null>>;

export type BehaviorId = keyof StructBehaviorTable & string;
export type BehaviorParams<K extends BehaviorId> = StructBehaviorTable[K];

// The default behaviors: each its own export, registered by its feature (`StructFeature.behaviors`).
export declare const FrameOnLoad: StructBehavior<BehaviorParams<'camera.behavior.frame-on-load'>>;
export declare const PropertiesOnLoad: StructBehavior<BehaviorParams<'scene.behavior.properties-on-load'>>;
export declare const FocusOnSwitch: StructBehavior<BehaviorParams<'focus.behavior.on-switch'>>;
export declare const TilesFollowCamera: StructBehavior<BehaviorParams<'particles.behavior.tiles-follow-camera'>>;
export declare const BackgroundFollowsUi: StructBehavior<BehaviorParams<'look.behavior.background-follows-ui'>>;
export declare const StopAudioOnStep: StructBehavior<BehaviorParams<'snapshots.behavior.stop-audio-on-step'>>;
export declare const OfferAnnotationsOnLoad: StructBehavior<BehaviorParams<'annotation.behavior.offer-on-load'>>;
export declare const KeepLightRestore: StructBehavior<BehaviorParams<'core.behavior.keep-light'>>;
export declare const PointerBindings: StructBehavior<BehaviorParams<'core.behavior.pointer-bindings'>>;
export declare const Keys: StructBehavior<BehaviorParams<'core.behavior.keys'>>;

/** `plugin.behaviors`: typed helpers over the `behavior.*` commands (each a `view` run, never undone). */
export interface StructBehaviors {
  /** Also `plugin.models.behaviors`, reactive. */
  list(): readonly BehaviorInfo[];
  register<P extends object>(behavior: StructBehavior<P>, params?: Partial<P>): Promise<StructResult>;
  /** Merged into the params below, key by key; a table by entry, `null` removing what an entry maps to. */
  update<K extends BehaviorId>(id: K, params: Partial<BehaviorParams<K>>): Promise<StructResult>;
  unregister(id: BehaviorId): Promise<StructResult>;
  enabled(id: BehaviorId): boolean;
  setEnabled(id: BehaviorId, on: boolean): Promise<StructResult>;
  /** Back to the composition's on/off and params; no `id`: every behavior. */
  reset(id?: BehaviorId): Promise<StructResult>;
}
