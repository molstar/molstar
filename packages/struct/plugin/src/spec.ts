/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec (plugin › Composition): features and extensions (one shape), lazy stubs by their declaration, a
// config patch, overrides of parts by id, the engine spec's last word. The default and the minimal spec, fresh values a
// host edits, are modules of their own (`spec-default.ts`, `spec-minimal.ts`): this one imports no feature. Each area
// adds its feature to those lists at its merge, and the fields its feature declares
// (`formats`, `session`, `targets`, …) to `StructFeature`.

import type { KeptFiles } from './security/kept-files.js';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginSpec } from '@molstar/engine/spec';
import type { CommandGroup, CommandMenuPrefix } from '@molstar/ui/commands/types';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import type { PluginState } from '@molstar/engine/state';
import type { Observable, ReadonlyState } from '@molstar/core/reactive';
import type { EngineCanvasEvent, EngineDataChange } from './engine/bridge.js';
import type { CanvasStatus, EngineView } from './engine/views.js';
import type { SettleSource } from './engine/settle.js';
import type { CheckpointLevel, CheckpointMarking } from './commands/checkpoint.js';
import type { StructMenuContribution } from './commands/menu-contribution.js';
import type { GeneratedPrefix, GeneratedRegistry } from './commands/menu-generated.js';
import type { RunGuard } from './commands/runner.js';
import type {
  RunScope,
  StructCommand,
  StructCommandContext,
  StructOrigin,
  StructResult,
  StructRunOptions,
  StructModels,
} from './commands/types.js';
import type { StructCommandManager } from './commands/table.js';
import type { StructPluginConfig, StructPluginConfigPatch } from './config.js';
import type { AssetReadSeam, HoldableClock, StructMediaPort, StructStorage } from './engine/ports.js';
import type { FeatureSession } from './session/types.js';
import type { EnginePartEngine } from './engine/spec.js';
import type { PointerHooks } from './events/input.js';
import type { LabelProvider } from './models/hover-labels.js';
import type { StructTool } from './features/tools/tool.js';
import type { ExtensionsPort, StructEngineContext } from './extensions/types.js';
import type { StubSession } from './extensions/session.js';
import type { StructPreset } from './features/look/presets.js';
import type { AddedWord } from './selection/added-words.js';
import type { TargetKeyword } from './selection/types.js';
import type {
  BehaviorId,
  BehaviorOverride,
  BehaviorParams,
  EventOf,
  StructBehavior,
  StructBehaviors,
  StructEventKind,
} from './behaviors/types.js';
import type { StructValueWord } from './values/types.js';
import type { LoadAction, StructFormat } from './load/types.js';
import { codeMessage } from './reporting/codes.js';
import { codedError } from './reporting/errors.js';
import type { LogContext, StructIssue } from './reporting/log.js';
import type { Ref } from './models/scene-types.js';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { TrackCell, TrackReading } from '@molstar/seq-viewer/headless';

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
  /**
   * The canvas's clicks taken while `take` says so (plugin › Events › Pointer): an overlay a press outside closes (the
   * viewer's command menu) closes on a click on the canvas, and the click does nothing else; a drag is no click.
   * Returns its removal.
   */
  readonly canvasClicks: { take(take: () => boolean): () => void };
  /** `options.storage` (plugin › Ports): what is kept between visits; in memory by default. */
  readonly storage: StructStorage;
  /** `options.persistKey`: namespaces what is stored. */
  readonly persistKey?: string;
  /** The read scope of the run in flight (plugin › Commands › Runner). */
  readonly runs: {
    scope(): RunScope | undefined;
    /** `fn` called as part of the open run: the page's own plugin run in it, which would never end, is refused. */
    calls<T>(fn: () => T): T;
  };
  /** Its own behaviors at run time (owner: the part, gone with the plugin), and the list (plugin › Behaviors). */
  readonly behaviors: Pick<StructBehaviors, 'register' | 'list'>;
  /**
   * The plugin's commands, untyped by id: how an extension's lane command composes others (a `group` joined by its
   * run's own signal, plugin › Extensions; a feature's are typed, `StructFeatureContext.commands`).
   */
  readonly commands: StructExtensionCommands;
  /**
   * A level of the session the checkpoint saves and restores beside the engine's tree (plugin › History › Checkpoint):
   * what an extension's commands keep (a step's Undo and a failed run put it back). Returns its removal. And its marks:
   * the document to go back to in a later run (Marks).
   */
  readonly checkpoint: { add(level: CheckpointLevel): () => void } & CheckpointMarking;
  /**
   * The clock port (plugin › Ports): what playback and transitions step on, never the host's timers; a run that renders
   * frame by frame holds it (`hold()`, The held clock).
   */
  readonly clock: HoldableClock;
}

/** A run by id with its args, untyped (an extension's view of the manager; a group's scope runs the same way). */
export type StructRunById = (id: string, args?: object, options?: StructRunOptions) => Promise<StructResult>;

/** The manager as an extension's context gives it (plugin › Extensions): runs and groups by id, untyped. */
export interface StructExtensionCommands {
  readonly run: StructRunById;
  /** Its definition while a command of this id is registered (a viewer's `view.*`: while a viewer is made), else none. */
  registered(id: string): unknown;
  group<R>(
    label: string,
    fn: (scope: { readonly run: StructRunById }) => Promise<R>,
    hooks?: undefined,
    options?: { signal?: AbortSignal; origin?: StructOrigin; scope?: RunScope },
  ): Promise<StructResult<R>>;
}

/**
 * What a feature's `models`, `commands` and `init` see. Built-in features also get the engine (never public), a guard
 * every run passes and the checkpoint's levels (plugin › Commands › Runner; plugin › History › Checkpoint).
 */
export interface StructFeatureContext extends Omit<StructExtensionContext, 'commands'> {
  /** The internal engine handle: built-in features only. */
  readonly engine: PluginContext;
  readonly runs: StructExtensionContext['runs'] & {
    guard(guard: RunGuard): () => void;
    /** The assets each run reads through, bound to its scope (the security feature's `forScope`). */
    scopeAssets(provider: (scope: RunScope) => AssetManager): () => void;
    /** The files a checkpoint keeps, and a restore is given again (the security feature's; plugin › History). */
    keepFiles(files: KeptFiles): () => void;
    /** What ends an engine read made now: the runs that write the engine and the plugin's stop; `bound`: that alone. */
    signals(bound?: boolean): readonly AbortSignal[];
    /**
     * Work every lane run (a commit or a group) does after its own, inside its transaction and step (plugin ›
     * Commands › Runner): what a feature keeps derived in the document (style layers' compiled cells). The returned
     * function removes it.
     */
    finish(work: (signal: AbortSignal) => Promise<void>): () => void;
    /** Runs `work` with the lane run's reads judged in a narrower scope (an open's: its file's), never a wider one. */
    narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T>;
    /** The gesture or the group a run is in: the same object until it ends (what is kept from its start). */
    turn(): object | undefined;
    /** Resolves once no lane run or group is open (its transaction applied): what reads the whole document waits. */
    idle(): Promise<void>;
    /**
     * Another scene is about to be shown by no run (a story that plays on); what it gives is called once it is: the
     * loads asked for before are stopped (plugin › Loading › A load under way).
     */
    replaces(): () => void;
    /**
     * A lane run is about to replace the scene as a whole, all it needs read: what plays stops, and the story and the
     * view go with the scene, back with it by Undo or when the run is not kept (plugin › History, A scene replaced).
     */
    replacing(): Promise<void>;
    /**
     * A step of the story is shown by `work`, its reads ended by `signal`: given up then, the document is as it was
     * before (plugin › History, What plays stops).
     */
    showing(signal: AbortSignal, work: () => Promise<void>): Promise<void>;
  };
  /**
   * The plugin's commands: what a feature runs on a person's or a link's behalf (a step's on-load links), and how a lane
   * command composes others (a `group` joined by its run's own signal, plugin › Commands).
   */
  readonly commands: StructCommandManager;
  /** A level of the session the checkpoint saves and restores beside the engine's tree. */
  readonly checkpoint: {
    add(level: CheckpointLevel): () => void;
    list(): readonly CheckpointLevel[];
  } & CheckpointMarking;
  /** The bridge's write of each engine update (plugin › Engine bridge): what derived models follow. */
  readonly engineData: ReadonlyState<EngineDataChange>;
  /** A source of the feature's own pending work `settle` waits for (its lazy parts, properties). */
  readonly settle: { add(source: SettleSource): () => void };
  /** The composed built-in features, in order (an extension's formats and session part are the extension host's). */
  readonly composed: readonly StructFeature[];
  /**
   * Every eager part, the features' then the extensions', in order: whose `settings`, `presets`, `loadActions` and target
   * keywords are read at creation (plugin › Extensions).
   */
  readonly parts: readonly StructFeature[];
  /** The composition's lazy parts, by their stubs: what the format registry lists before they load. */
  readonly lazy: readonly LazyStructExtension[];
  /** The media port (plugin › Ports): what plays a description's audio; none headless. */
  readonly media?: StructMediaPort;
  /** The attached views, the engine's side (plugin › Lifetime, Views): what the canvas and camera follow. */
  readonly views: ReadonlyState<readonly EngineView[]>;
  /** The canvas now (plugin › Lifetime, The canvas's making). */
  readonly canvas: ReadonlyState<CanvasStatus>;
  /**
   * Resolves once no canvas is being made: a run that reads or draws first, then needs the canvas, waits here (a command
   * that needs it from its start says `usesCanvas`). Rejects with `aborted` when `signal` aborts.
   */
  canvasMade(signal?: AbortSignal): Promise<void>;
  /** The attached canvas's events (woken, drew, its backend changed): what mirrors the camera once a frame. */
  readonly canvasEvents: Observable<EngineCanvasEvent>;
  /** Each representation the engine made, by ref (the bridge's `representations`): what the selection marks again. */
  readonly engineRepresentations: Observable<string>;
  /** The engine started a snapshot's transition on its own timers (the bridge's `transitions`): the story takes it over. */
  readonly engineTransitions: Observable<void>;
  /** The engine's state animation playing now, by its name (the bridge's `animation`): what the animation feature reads. */
  readonly engineAnimation: ReadonlyState<string | undefined>;
  /** Each snapshot the engine applied (the bridge's `snapshotApplied`): a story's step shown on the engine's own path. */
  readonly engineSnapshotApplied: Observable<PluginState.Snapshot>;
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
  /** Every composed part's sequence tracks (eager extensions' too), in the composed order (plugin › Sequence). */
  readonly sequenceTracks?: readonly SequenceTrackProvider[];
  /** Every composed part's tools, in the composed order (plugin › Tools › Tool mode). */
  readonly tools: readonly StructTool<any>[];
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
  /** Tracks it adds to the sequence band, after the built-ins (plugin › Sequence › Tracks). */
  readonly sequenceTracks?: readonly SequenceTrackProvider[];
  /** Words of `plugin.value` (plugin › Values): one value of the scene by the name of what has it. */
  values?(ctx: StructFeatureContext): readonly StructValueWord[];
  /** Tools it adds: modes that claim the canvas's clicks, turned on by `tool.set` (plugin › Tools › Tool mode). */
  readonly tools?: readonly StructTool<any>[];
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
 * A track's Seq* layer (plugin › Sequence › Tracks): its params; with `values` or `ranges`, the data it draws, asked for
 * each residue of each chain shown (`at`: its first atom, reused: read it, never keep it), so a track is one function
 * of a residue, its cell's and its label's too. The band describes it to Seq*, whose layers name their data by
 * address, and only the description holds the chains' addresses.
 */
export interface SequenceTrackLayer {
  readonly [param: string]: unknown;
  /** The residue's value; undefined or NaN: none. */
  readonly values?: (at: StructureElement.Location) => number | undefined;
  /** The residue's category (Seq*'s `category`, what a color reads); consecutive residues of one are one range. */
  readonly ranges?: (at: StructureElement.Location) => string | undefined;
}

/** What a track is asked for: a structure, its data (none while it is not loaded) and the plugin's models. */
export interface SequenceTrackContext {
  readonly structure: Ref;
  readonly data?: Structure;
  readonly models: StructModels;
}

/**
 * A track of the sequence band (plugin › Sequence › Tracks): its id (`sequence.add-track`'s name), its label, and the
 * Seq* layer it draws for a structure (`{ type: 'ruler' }`, a theme's layer). One that throws is left out with a
 * warning, the band kept (EC-123).
 */
export interface SequenceTrackProvider {
  readonly id: string;
  readonly label: string;
  /** Its layer; undefined: nothing to draw now (the membrane is hidden). */
  layer(ctx: SequenceTrackContext): SequenceTrackLayer | undefined;
  /**
   * What it says at a residue, in its words (Seq*'s `TrackCell`): the lens, a pin and the band's hover card say it, the
   * viewer wires nothing. `at`: the residue's first atom (reused), none where none is modeled. Say a quantity by the
   * function its 3D label does. None: the value as Seq* reads it.
   */
  readonly cell?: (reading: TrackReading, at: StructureElement.Location | undefined) => ReturnType<TrackCell>;
  /** Whether the structure has what it draws (listed in the band's menus, else refused): true, or why not. */
  applies?(ctx: SequenceTrackContext): boolean | string;
  /**
   * Its data read before it draws (a report fetched): a promise while there is something to read, else undefined. Read
   * through `assets` (the run's scope); `signal`: stopped with the command it is read for.
   */
  prepare?(
    ctx: SequenceTrackContext & { readonly assets: AssetManager; readonly signal?: AbortSignal },
  ): Promise<void> | undefined;
  /**
   * What its picture was made from beside the structure's models: changed at an engine update, the band draws it again
   * (a charge set, a membrane). Another model or frame is the band's to follow, never the provider's to say.
   */
  version?(ctx: SequenceTrackContext): unknown;
  /**
   * It reads where the atoms are (a membrane's sides, a distance): asked for each copy of a chain, which are otherwise
   * asked once for them all. Positions are the structure's own, as its data has them: a move of the whole changes none.
   */
  readonly readsPositions?: boolean;
  /** A lazy extension's track (declared by its stub): the extension, loaded before a band command shows the track. */
  readonly owner?: string;
  /** A lazy extension's track: whether its part is in (the plugin's; none for an eager part's). */
  loaded?(): boolean;
  /** Shown by default in a structure's band where this holds (a model with a confidence score): no band set yet. */
  auto?(data: Structure): boolean;
}

/**
 * A feature from another package: the same shape, plus a version written in a session's `requires`; it sees the
 * extension's context.
 */
export interface StructExtension extends StructFeature {
  readonly version?: string;
  models?(ctx: StructExtensionContext): Readonly<Record<string, object>>;
  commands?(ctx: StructExtensionContext): readonly StructCommand[];
  values?(ctx: StructExtensionContext): readonly StructValueWord[];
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
    /**
     * Its commands, whole but their runs (ui's commands §4.2.1): found, keyed, asked for and judged before it loads as
     * after. Without `params` it does not say what it takes: picked, its part loads before it asks. An `effect` declared
     * must be the loaded command's.
     */
    readonly commands?: readonly (Omit<StructCommand, 'run' | 'dryRun' | 'effect'> &
      Partial<Pick<StructCommand, 'effect'>>)[];
    /** Registered when it loads; overrides are checked against these. */
    readonly behaviors?: readonly Pick<StructBehavior, 'id' | 'label'>[];
    /** The formats its reader owns: listed `lazy` until it loads (EC-54, EC-57). */
    readonly formats?: readonly StructFormat[];
    /** The prefixes of its generated commands: keys and overrides naming them pass before it loads (EC-10). */
    readonly generated?: readonly GeneratedPrefix[];
    /**
     * Its command menu prefixes (a palette prefix is a place: its label declared, plugin › Extensions › Lazy): listed
     * before it loads; typing one loads it, its rows the loaded part's own once it is in.
     */
    readonly prefixes?: readonly Pick<CommandMenuPrefix, 'char' | 'title' | 'placeholder'>[];
    /** Its session kinds and the v5 transformer ids it translates: a session naming one loads it first (EC-140). */
    readonly session?: StubSession;
    /**
     * Its sequence tracks by id and label (plugin › Sequence › Tracks): listed before it loads, a band command showing
     * one loads it, the layer the loaded part's own.
     */
    readonly sequenceTracks?: readonly Pick<SequenceTrackProvider, 'id' | 'label' | 'auto' | 'applies'>[];
    /**
     * Its command areas besides its id (plugin › Commands › Ids: `pae` for `pae.fetch`): no two extensions declare one.
     */
    readonly areas?: readonly string[];
    /**
     * The color themes its engine hook registers, by name, label and category (plugin › Themes › On demand): listed in
     * the catalog before it loads; a theme of these named (a preset, a pick, a document) loads it first.
     */
    /** `applies`: where the theme applies, read cheaply before the extension loads (plugin › Themes › Catalog). */
    readonly themes?: readonly {
      readonly name: string;
      readonly label: string;
      readonly category: string;
      readonly applies?: (structure: Structure) => boolean;
    }[];
    /** Its presets (pure choices over the facts: no engine code), in the catalog from creation (plugin › Presets). */
    readonly presets?: readonly StructPreset[];
    /** Its hover label lines by id (plugin › Interaction › Labels): each the loaded part's own `line`, none before. */
    readonly labels?: readonly Pick<LabelProvider, 'id' | 'priority' | 'group'>[];
    /** Its target keywords (plugin › Targets): read with the composed ones from creation. */
    readonly keywords?: readonly TargetKeyword[];
    /** Its words (plugin › Targets › Added words), read from creation; the loaded part's `words` replace them. */
    readonly words?: readonly AddedWord[];
  };
  load(): Promise<StructExtension>;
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
  | 'volume'
  | 'particles'
  | 'sequence'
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
      const problem = checkArgs(paramFields(params), options);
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
