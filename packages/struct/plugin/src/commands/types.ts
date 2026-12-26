/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A Struct* command (plugin › Commands): `@molstar/ui`'s `CommandDefinition` over the plugin's context, with what the
// plugin needs beside it. One definition per operation; `plugin.api` is generated from them (`table.ts`).

import type { AssetManager } from '@molstar/core/util/assets';
import type { HistoryModel } from '@molstar/ui/history/history-model';
import type { LogModel } from '@molstar/ui/log/log-model';
import type {
  CommandDefinition,
  CommandEffect,
  CommandResult,
  CommandRunOptions,
  RunOutcome,
} from '@molstar/ui/commands/types';
import type { Checkpoint } from './checkpoint.js';
import type { LoadsModel } from './loads.js';

/** Who asked (the security design's origins): a load reads in a scope carrying it; a link runs only `safe` commands. */
export type StructOrigin = 'person' | 'host' | 'url' | 'file' | 'link' | 'script';

/** The scope a run reads in (plugin › Commands › Runner): its origin, and what the read policy adds (allowed hosts). */
export interface RunScope {
  readonly origin: StructOrigin;
  readonly [more: string]: unknown;
}

/**
 * `plugin.models`: reactive, read-only from outside. Each area adds its models to this interface where it defines them
 * (`declare module` on this file), and its feature's `models` gives them; an extension's are under `ext[id]`.
 */
export interface StructModels {
  /** Undo and redo (`@molstar/ui`'s `HistoryModel`); each step a commit run or a group. */
  readonly history: HistoryModel<Checkpoint>;
  /** One bounded log (`@molstar/ui`'s `LogModel`). */
  readonly log: LogModel;
  /** The loads on their way and those that failed (plugin › Loading › A load under way). */
  readonly loads: LoadsModel;
  /** Extensions' models by extension id. */
  readonly ext: Readonly<Record<string, Readonly<Record<string, object>>>>;
}

/** What a command's `run`, `when` and params see: the plugin's, the same for every run (a run's own is its options). */
export interface StructCommandContext {
  readonly models: StructModels;
  /**
   * The assets this run reads through, judged by its own scope (its origin; plugin › Commands › Runner): set per run
   * when the security feature is composed. A `view` or `read` run beside the lane reads through it, never as the lane.
   */
  readonly assets?: AssetManager;
}

/** What `unrecorded` marks a run's options with. */
export const NoStep: unique symbol = Symbol('struct.no-step');

/**
 * A Struct* run's options: `@molstar/ui`'s `CommandRunOptions` (`signal`, `dryRun`, `origin`, `gesture`, `onProgress`,
 * passed to the command as `run`'s fourth argument), `origin` narrowed to Struct*'s, and the read scope a run carries
 * past its origin (a file's confirmed hosts). Not `confirm`: a destructive command takes it in its args.
 */
export interface StructRunOptions extends CommandRunOptions {
  origin?: StructOrigin;
  /** The scope its reads are judged in; default `{ origin }` (plugin › Commands › Runner). */
  scope?: RunScope;
  /**
   * A run nobody waits on (a view's preview): no task in `models.tasks`, and its `command` occurrence says so (`quiet`)
   * for a status line to pass over (plugin › Reporting › Tasks). Its failures are logged as any run's.
   */
  quiet?: boolean;
  /**
   * Made in passing (a click on nothing): where it changes nothing nobody is told. The gesture's, not the command's: a
   * key or a button that runs the same command is answered.
   */
  passing?: boolean;
  /**
   * Whether its task holds the app while it runs (the viewer's busy overlay, past its wait), over the command's own
   * `holds`, either way (plugin › Reporting › Tasks; v5's `useOverlay`).
   */
  holds?: boolean;
  /**
   * A press: a person made this run on what is on the page (plugin › Commands › Runner, Who is told). Default: a run
   * given `origin: 'person'` is one. It says who hears of the end, never what the run may do.
   */
  pressed?: boolean;
  /** The caller sets the camera itself: what this run loads is not framed (plugin › Loading, `loaded`). */
  setsCamera?: boolean;
  /** No step (`unrecorded`): not a caller's to say by name. */
  readonly [NoStep]?: true | 'again';
  /** What the run stands in (plugin › Commands › Runner, An inner run): the runner's to set, for a group's. */
  within?: Standing;
  /** What the command's `before` gave (plugin › Commands › Runner, Before the lane): the runner's to set. */
  prepared?: PreparedRun;
  /** The task this run is a part of, from the press on (plugin › Commands › Runner, Before the lane): the runner's. */
  aheadRun?: number;
  /** With `replacesScene`: the last load asked for when this run was (plugin › Loading): the runner's to set. */
  asked?: number;
}

/**
 * A run's or a group's options as no step's, Undo and Redo as they are: for who says a state of its own and says it again
 * after each undo and redo (a page's scene; plugin › History, Outside it). An inner run is its outer's. Not an option by
 * name: a run that Undo cannot take back would be anybody's, a link's and an agent's too.
 */
export const unrecorded = <O extends object>(options: O): O & StructRunOptions => ({ ...options, [NoStep]: true });

/**
 * What the plugin runs by itself, in no run (a tool put down as what it holds goes): the host's rights, and said as its
 * own doing (plugin › Commands › Runner, Who is told).
 */
export const PluginsOwn = { origin: 'host', scope: { origin: 'host', depth: 1 } } as const satisfies StructRunOptions;

/** What an inner run stands in: the run or the group that made it. */
export interface Standing {
  readonly scope: RunScope;
  /** The run it is part of, at any depth, or the group a press made; none: a group of no run's. */
  readonly run?: number;
  /** The lane's run or group it is in, at any depth: an open that reads as its file narrows it too. */
  readonly lane?: number;
  /** The title of the group a press made that it is in: told once, by it. */
  readonly group?: string;
  readonly pressed?: true;
}

/** What a run did before it waited for the lane; `dispose` once the run ended, however it did. */
export interface PreparedRun {
  /**
   * Asked once the run answered: true, once it is known, runs it again, and its answer is that run's (it made way for
   * another that then failed).
   */
  again?(signal: AbortSignal): Promise<boolean>;
  /** How often the camera had been put somewhere (`Camera.placements`) when the run was asked for (a load's). */
  placements?: number;
  /** The run is over; `ok`: it was, its step taken. */
  dispose(ok: boolean): void;
}

/**
 * What a command's `run` returns: ui's `CommandResult`, its `data` the caller's typed `value`; `label` names its history
 * step (default: the command's title), `target` what it changed (default: its `target` argument when that is text;
 * plugin › History). `leftOut` is the runner's: the parts of a target that selected nothing, in `message` too (plugin ›
 * Commands › Runner).
 */
export type StructCommandReturn<R> = CommandResult & { data?: R; label?: string; target?: string; leftOut?: string };

/** A run's result: `@molstar/ui`'s `RunOutcome`, never thrown; `detail.code` a specific code on a failure that has one. */
export type StructResult<T = unknown> = RunOutcome<T>;

/** What a dry run answers: what would change, changing nothing. */
export interface SceneDiff {
  readonly added: readonly string[];
  readonly removed: readonly string[];
  readonly changed: readonly string[];
}

/**
 * A Struct* command: ui's definition over the plugin's context. Its `run` returns ui's `CommandResult` with typed `data`
 * and fails by throwing a coded error (`failed`, its code the result's `detail`); it gets the run's options as a fourth
 * argument. The base's `view` ("open where it lives") is the viewer's, never in a plugin definition.
 */
export interface StructCommand<P extends object = object, R = unknown>
  extends Omit<CommandDefinition<StructCommandContext>, 'run' | 'view' | 'dryRun' | 'effect'> {
  /** What a run may change: decides undo and concurrency (plugin › Commands, Effects). */
  effect: CommandEffect;
  /** May run from a link in a description; view and read only. */
  safe?: boolean;
  /** Default true; false: the run cannot stop, its task shows no Cancel. */
  cancellable?: boolean;
  /**
   * Its runs hold the app while they run (a person waits on them: an export, a structural alignment): their task says
   * so (`StructTask.holds`), and a viewer shows it over everything past its wait; a run's `holds` overrides it. Default
   * false: the status line's pill (plugin › Reporting › Tasks).
   */
  holds?: boolean;
  /** Its result changes the scene's shape (the scene panel re-derives groups). */
  reshapesScene?: boolean;
  /** Takes an optional `view` (camera, image commands). */
  view?: boolean;
  /**
   * What it does with a canvas is not what it does without one (it frames, it keeps the camera): with these values a
   * run waits for one being made, and runs at once with none (plugin › Commands › Runner, The canvas's making). Not
   * needed where `when` asks for a view (`struct.view.none`): that waits by itself.
   */
  usesCanvas?(args: P): boolean;
  /** What would change, changing nothing (a `SceneDiff`, an export's plan). */
  dryRun?(args: P, ctx: StructCommandContext, signal: AbortSignal, options?: StructRunOptions): Promise<object>;
  /**
   * A `view` run that rebuilds the document's data (showing a snapshot step): not checked against its effect, run in
   * one engine transaction, and the redo list dropped (what it replaced is no longer what a redo would restore).
   */
  replacesData?: boolean;
  /**
   * An `output` that changes the document while it runs (a video playing a story): the runner checkpoints the document
   * (the tree, every level) before it and restores it after it, on every outcome, outside History; not checked against
   * its effect (plugin › Commands › Effects).
   */
  restores?: boolean;
  /** Runs with the same key in one gesture are one undo step (a drag). */
  coalesce?: string;
  /** Each run adds to what the last one did (a nudge), instead of saying the whole value: never run again by itself. */
  addsUp?: true;
  /**
   * What a run does before it waits for the lane (plugin › Commands › Runner, Before the lane): what takes long and
   * changes nothing, a file read. Its answer is the run's `options.prepared`; what it throws, the run fails with at its
   * turn. Not called for a run inside a group or another run (which has the lane), nor for one refused already: `run`
   * does without it then.
   */
  before?(
    args: P,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
  ): Promise<PreparedRun | undefined>;
  /**
   * With `before`: the answer of a run that would change nothing, known now (plugin › Commands › Runner, Before the
   * lane). Asked of one that is not refused, when no other run is in flight; answered, nothing runs.
   */
  unchanged?(args: P, options: StructRunOptions): (StructCommandReturn<R> & { changed: false }) | undefined;
  /**
   * It brings something into the scene (plugin › Loading › A load under way): what, in a word or two ("1TQN"; an
   * address by `locationName`, never as it is), told while
   * it is on its way (`models.loads`). Such runs land in the order they were asked for. Undefined: not this run.
   */
  loads?(args: P, options: StructRunOptions): string | undefined;
  /**
   * The text that says what it acts on, where no `structure` or `target` does (a script's): by code it waits for the
   * loads its asker began before it, a press for those the text names (plugin › Loading › A load under way).
   */
  actsOn?(args: P): string;
  /** What did not happen when a load it waited for failed ("nothing was colored"); default "nothing was changed". */
  nothing?: string;
  /** What is on its way is not wanted once it ran: the scene is another (a session opened). */
  replacesScene?(args: P): boolean;
  /** Features or extensions the command needs: absent, the run is `blocked` (`struct.command.needs-missing`). */
  needs?: readonly string[];
  /** Kept in the record of runs (default true). */
  record?: boolean;
  /**
   * A `view` command that may queue a commit (its own run and step: the measure tool's finishing pick). Only such a
   * view run may add a step; conformance undoes the steps it queued (plugin › Commands › Conformance).
   */
  queues?: boolean;
  run(
    args: P,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
  ): Promise<StructCommandReturn<R>>;
}

/** A feature's commands as a typed record (plugin › Commands): each keeps its args and result types. */
export function defineCommands<const T extends Record<string, StructCommand>>(commands: T): T {
  return commands;
}
