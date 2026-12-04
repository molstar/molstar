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
   * Whether its task holds the app while it runs (the viewer's busy overlay, past its wait), over the command's own
   * `holds`, either way (plugin › Reporting › Tasks; v5's `useOverlay`).
   */
  holds?: boolean;
}

/**
 * What a command's `run` returns: ui's `CommandResult`, its `data` the caller's typed `value`; `label` names its history
 * step (default: the command's title), `target` what it changed (default: its `target` argument when that is text;
 * plugin › History).
 */
export type StructCommandReturn<R> = CommandResult & { data?: R; label?: string; target?: string };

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
