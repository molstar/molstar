/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Behaviors (plugin › Behaviors): what the plugin does on its own, each a declared trigger (an event, a state, a
// gesture, a key) wired to an effect (a command), with params; registered, updated and unregistered at run time,
// listed, switched off and replaced by id. The ids and their params are `StructBehaviorTable`'s; each area adds its
// own where it defines the behavior (`declare module '…/behaviors/types.js'`), as the command table.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommandManager } from '../commands/table.js';
import type { StructModels, StructOrigin, StructResult } from '../commands/types.js';
import type { StructIssue } from '../reporting/log.js';

/** A run that ended (plugin › Behaviors › Events): every run the runner ran, refused or not. */
export interface CommandRunEvent {
  /** The run's id: the log's context names it. */
  readonly run: number;
  readonly id: string;
  readonly args: object;
  readonly origin: StructOrigin;
  /**
   * What made it (plugin › Commands › Runner, Who is told): a press on the page, a behavior; none: the page's own code,
   * which has the answer.
   */
  readonly by?: 'press' | 'behavior';
  /** The run it is part of (a command that composes others): that one's end is the answer. */
  readonly within?: number;
  /** The title of the group a press made that it is in: that one's end is told, once (`commands.outcomes`). */
  readonly group?: string;
  /** Run quiet (`StructRunOptions.quiet`: a view's preview): a status line passes over it. */
  readonly quiet?: true;
  /** Made in passing (`StructRunOptions.passing`: a click on nothing): one that changed nothing says nothing. */
  readonly passing?: true;
  /** The gesture it ran in (a transaction's sends: a drag's runs share one), none for a run of its own. */
  readonly gesture?: string;
  /**
   * Its step ends with the gesture: `history`'s `committed` with this gesture tells it then, and a gesture put back (a
   * cancelled drag) tells nothing.
   */
  readonly gestureOpen?: true;
  readonly result: StructResult;
  readonly durationMs: number;
}

/** A history step committed, undone or redone. */
export interface HistoryEvent {
  readonly kind: 'committed' | 'undone' | 'redone';
  readonly label: string;
  /** The gesture whose step it is (`committed`), none for a run's own. */
  readonly gesture?: string;
}

/**
 * The plugin's occurrences by kind (plugin › Behaviors › Events): what a behavior's `event` trigger names. The areas
 * add theirs where they emit them (`loaded`, `hover`, `click`, …) with `declare module`.
 */
export interface StructEventTable {
  readonly command: CommandRunEvent;
  readonly history: HistoryEvent;
}

export type StructEventKind = keyof StructEventTable & string;
export type EventOf<K extends StructEventKind> = StructEventTable[K];

/** What a behavior listens to, declared: listed ("Runs on: a load") and the only streams its context opens. */
export type BehaviorTrigger =
  /** An occurrence, built-in or an extension's (`ext.<id>.<event>`). */
  | { readonly event: StructEventKind | `ext.${string}.${string}` }
  /** A state of a model: runs once at register with its current value, then on each change. */
  | { readonly state: keyof StructModels & string }
  /** A pointer gesture before its event: `<surface>.<gesture>`, `*.click`, `*`. */
  | { readonly gesture: string }
  /** A key in a keymap scope: `global`, `canvas`, `panel:<tab>`, `*`. */
  | { readonly key: string };

export interface ModifierKeys {
  readonly shift: boolean;
  readonly alt: boolean;
  readonly control: boolean;
  readonly meta: boolean;
}

/**
 * What a picked visual links to (plugin › Events › Bindings): a step's key, or link commands (the link table's), as a
 * MolViewSpec primitive carries them (`snapshot_key`, `molstar_markdown_commands`).
 */
export interface GestureLink {
  readonly snapshotKey?: string;
  readonly commands?: Readonly<Record<string, unknown>>;
}

/** A pointer gesture as the behaviors get it, before its event. */
export interface GestureInput {
  readonly surface: string;
  /** `click-link`: a click on a visual that links (`link`) first; a plain `click` when nothing takes it. */
  readonly gesture: 'click' | 'click-link' | 'dblclick' | 'drag-start' | 'drag' | 'drag-end';
  readonly target?: unknown;
  /**
   * A pick of a volume, a shape or a particle list (a `NodePart`, plain JSON): what a selection binding runs with
   * (plugin › Selection › A selection of any kind); a binding of another command runs nothing on it.
   */
  readonly part?: unknown;
  readonly link?: GestureLink;
  readonly viewId?: string;
  readonly modifiers: ModifierKeys;
  readonly button: number;
  /** 2: the second click of a double click (a `dblclick` follows it). */
  readonly count?: 1 | 2;
  /** A double click on nothing: the command its first click ran (a binding runs it not again). */
  readonly ran?: string;
}

/** A key as the behaviors get it: the chord as text (`mod+z`) and the scope that received it. */
export interface KeyInput {
  readonly key: string;
  readonly modifiers: ModifierKeys;
  readonly scope: string;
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
  event<K extends StructEventKind>(kind: K, fn: (e: EventOf<K>) => void): void;
  event(kind: `ext.${string}.${string}`, fn: (e: unknown) => void): void;
  /** A declared model; `select` reads a state within it. */
  state<T>(
    model: keyof StructModels & string,
    select: (models: StructModels) => ReadonlyState<T>,
    fn: (value: T) => void,
  ): void;
  /** A declared gesture pattern; returns the command it started when it took the gesture. */
  gesture(pattern: string, fn: (g: GestureInput) => string | undefined): void;
  /** A declared key scope; returns the command it started when it took the key. */
  key(scope: string, fn: (k: KeyInput) => string | undefined): void;
  /** Its effects: commands with the trigger's origin and the chain's depth (plugin › Behaviors › Origin). */
  readonly run: StructCommandManager['run'];
  readonly group: StructCommandManager['group'];
  report(issue: StructIssue): void;
  /** Whether the composition has the command now (a binding to one it lacks is skipped, EC-390). */
  hasCommand(id: string): boolean;
}

/** What a built-in's params function reads: the engine, up (plugin › Behaviors › Composed); never a host's. */
export interface StructBehaviorParamsContext {
  readonly engine: import('@molstar/engine/context').PluginContext;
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
  /** What Settings groups it under (`Focus`); its owner's when omitted. */
  readonly category?: string;
  /**
   * Each with its default: the Settings form; an update is checked against them. A built-in feature's may be a
   * function of the engine, read at the first ask (its params, its switch on; plugin › Behaviors › Composed): params
   * that are the engine's own (a representation's).
   */
  readonly params: PD.For<P> | ((ctx: StructBehaviorParamsContext) => PD.For<P> | Promise<PD.For<P>>);
  /** Its default on/off; on when omitted. */
  readonly enabled?: boolean;
  readonly triggers: readonly BehaviorTrigger[];
  /**
   * A layer's params checked past their kinds (a `Value` param's shape): an update refused (`struct.behavior.invalid`),
   * a kept layer dropped (`struct.settings.dropped`), an override failing creation. `field` as `params.<name>…`.
   */
  check?(params: Partial<P>): { field: string; message: string; allowed?: string[] } | undefined;
  /** What it does per trigger, for Help (`canvas.click`: Focus); a replacement gives its own. */
  explain?(params: P): readonly { trigger: string; label: string }[];
  register(ctx: StructBehaviorContext, params: P): BehaviorHandle<P>;
}

/** A row of `plugin.models.behaviors`. */
export interface BehaviorInfo {
  readonly id: string;
  readonly label: string;
  readonly description?: string;
  /** What Settings groups it under: the behavior's `category`, else its owner. */
  readonly category: string;
  /** The feature or extension that registered it, `host` for a host's. */
  readonly owner: string;
  readonly triggers: readonly BehaviorTrigger[];
  readonly enabled: boolean;
  readonly params: object;
  /** Without the person's (kept) layer: the composition's under the host's, what `behavior.reset` goes back to. */
  readonly defaults: { readonly enabled: boolean; readonly params: object };
  /** `failed`: it threw and was unregistered; on again registers it. */
  readonly state: 'on' | 'off' | 'failed';
  readonly issue?: StructIssue;
  readonly last?: { readonly command: string; readonly outcome: StructResult };
}

/** `plugin.models.behaviors`: the registered behaviors, in registration order. */
export type BehaviorsModel = ReadonlyState<readonly BehaviorInfo[]>;

/** The behaviors' params by id; each area adds the ids it registers (`declare module`). */
export interface StructBehaviorTable {}

/** The gesture bindings: `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` to do nothing. */
export type Bindings = Readonly<Record<string, string | null>>;

/**
 * The keys over the commands' `shortcut`s: a command id → a key, a list of keys, `null` for none; in an update,
 * `undefined` removes the entry from that layer (the layer below shows again).
 */
export type KeyTable = Readonly<Record<string, string | readonly string[] | null | undefined>>;

export type BehaviorId = keyof StructBehaviorTable & string;
export type BehaviorParams<K extends BehaviorId> = StructBehaviorTable[K];

/** A behavior's override in a spec: `null` removes it, a behavior replaces it, `{ enabled, params }` patches. */
export type BehaviorOverride<P extends object> =
  | null
  | StructBehavior<P>
  | { readonly enabled?: boolean; readonly params?: Partial<P> };

/** `plugin.behaviors`: typed helpers over the `behavior.*` commands (each a `view` run, never undone). */
export interface StructBehaviors {
  /** Also `plugin.models.behaviors`, reactive. */
  list(): readonly BehaviorInfo[];
  /**
   * What it does per trigger now (its `explain` over its params: `canvas.click@interact` → `focus.set`, or a
   * replacement's own words), for Help; none without an `explain`, or when it throws.
   */
  explain(id: BehaviorId): readonly { readonly trigger: string; readonly label: string }[] | undefined;
  /** Its params' definitions (`PD`, a built-in's resolved from the engine): what a Settings form draws. */
  params(id: BehaviorId): Promise<PD.Params | undefined>;
  register<P extends object>(behavior: StructBehavior<P>, params?: Partial<P>): Promise<StructResult>;
  /** Merged into the params below, key by key; a table by entry. */
  update<K extends BehaviorId>(id: K, params: Partial<BehaviorParams<K>>): Promise<StructResult>;
  unregister(id: BehaviorId): Promise<StructResult>;
  enabled(id: BehaviorId): boolean;
  setEnabled(id: BehaviorId, on: boolean): Promise<StructResult>;
  /** The person's kept layer forgotten: back to the host's, else the composition's; no `id`: every behavior. */
  reset(id?: BehaviorId): Promise<StructResult>;
}

declare module '../commands/types.js' {
  interface StructModels {
    /** The registered behaviors, in registration order (plugin › Behaviors). */
    readonly behaviors: BehaviorsModel;
  }
}
