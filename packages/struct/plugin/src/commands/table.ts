/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The typed command map (plugin › Commands › Typed): every built-in command id with its args and result, and the types
// generated from it: `run`'s args and result by id, a dry run's value, `plugin.commands` and `plugin.api`. Each area adds
// its ids to `StructCommandTable` where it defines them (`declare module '../../commands/table.js'`); an id not in it
// (an extension's) runs untyped.

import type { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandGroupHooks } from '@molstar/ui/commands/types';
import type { SceneDiff, StructCommandContext, StructOrigin, StructResult, StructRunOptions } from './types.js';

export type Cmd<A, R = void> = { args: A; result: R };
export type NoArgs = Record<never, never>;

/** What an undo, a redo and a move answer: the step, and what could not be made again, by name (a file not read). */
export interface HistoryMoved {
  readonly step: number;
  readonly notRestored?: readonly string[];
}

/** Every built-in command id with its args and result; the areas add theirs. */
export interface StructCommandTable {
  'history.undo': Cmd<NoArgs, HistoryMoved>;
  'history.redo': Cmd<NoArgs, HistoryMoved>;
  /** History's Undo to and Redo to: the position after `step`. */
  'history.go': Cmd<{ step: number }, HistoryMoved>;
}

/** A dry run's value per id: the areas whose dry run answers more than a `SceneDiff` add theirs (an export's plan). */
export interface StructDryRunTable {}

export type StructCommandId = keyof StructCommandTable;
export type ArgsOf<K extends StructCommandId> = StructCommandTable[K]['args'];
export type ResultOf<K extends StructCommandId> = StructCommandTable[K]['result'];
export type DryRunOf<K extends StructCommandId> = K extends keyof StructDryRunTable ? StructDryRunTable[K] : SceneDiff;

/** `run`'s args and options: required args when a command has a required field; untyped for extensions' ids. */
export type RunRest<K extends string, O extends StructRunOptions> = K extends StructCommandId
  ? NoArgs extends ArgsOf<K>
    ? [args?: ArgsOf<K>, options?: O]
    : [args: ArgsOf<K>, options?: O]
  : [args?: object, options?: O];

export type RunResult<K extends string, O extends StructRunOptions> = K extends StructCommandId
  ? O extends { dryRun: true }
    ? DryRunOf<K>
    : ResultOf<K>
  : unknown;

/** What a group's `fn` gets: its signal, a `run` bound to the group, and `group` to nest one the same way. */
export interface StructGroupScope {
  readonly signal: AbortSignal;
  run<K extends string, O extends StructRunOptions = StructRunOptions>(
    id: K,
    ...rest: RunRest<K, O>
  ): Promise<StructResult<RunResult<K, O>>>;
  group<R>(
    label: string,
    fn: (scope: StructGroupScope) => Promise<R>,
    options?: { origin?: StructOrigin },
  ): Promise<StructResult<R>>;
}

/** `plugin.commands`: `@molstar/ui`'s `CommandManager` itself, its `run` and `group` typed by the table. */
export type StructCommandManager = Omit<CommandManager<StructCommandContext>, 'run' | 'group'> & {
  run<K extends string, O extends StructRunOptions = StructRunOptions>(
    id: K,
    ...rest: RunRest<K, O>
  ): Promise<StructResult<RunResult<K, O>>>;
  /** Several runs as one history step, all or nothing; `hooks` default to the plugin's checkpoint. */
  group<R>(
    label: string,
    fn: (scope: StructGroupScope) => Promise<R>,
    hooks?: CommandGroupHooks,
    options?: Pick<StructRunOptions, 'signal' | 'origin' | 'scope'>,
  ): Promise<StructResult<R>>;
};

type Camel<S extends string> = S extends `${infer H}-${infer T}` ? `${H}${Capitalize<Camel<T>>}` : S;
type AreaOf<K> = K extends `${infer A}.${string}` ? A : never;

export type ApiFn<K extends StructCommandId> =
  NoArgs extends ArgsOf<K>
    ? (args?: ArgsOf<K>, options?: StructRunOptions) => Promise<StructResult<ResultOf<K>>>
    : (args: ArgsOf<K>, options?: StructRunOptions) => Promise<StructResult<ResultOf<K>>>;

/** `plugin.api.<area>.<fn>`: `plugin.api.history.go(args)` is `run('history.go', args)`. */
export type StructApi = {
  readonly [A in AreaOf<StructCommandId>]: {
    readonly [K in StructCommandId as K extends `${A}.${infer V}` ? Camel<V> : never]: ApiFn<K>;
  };
};
