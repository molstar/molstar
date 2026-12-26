/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A group as one step (plugin › History, Groups): ui's group hooks, its checkpoint and transaction from the first run to
// the last, what its rollback could not bring back.

import type { CommandGroupHooks, RunOutcome } from '@molstar/ui/commands/types';
import type { HistoryContext, HistoryModel } from '@molstar/ui/history/history-model';
import type { RunTasks } from '../models/tasks.js';
import type { Checkpoint, NotRestored } from './checkpoint.js';
import type { RunObserver, RunsInFlight } from './in-flight.js';
import type { Lane } from './lane.js';
import { type NotRestoredReport, withLost } from './not-restored.js';
import { runOrigin } from './run-scope.js';
import type { Standings } from './standing.js';
import type { Steps } from './steps.js';
import { pluginDisposed } from './stops.js';
import type { RunScope, StructRunOptions } from './types.js';
import type { ViewHolds } from './view-holds.js';

export interface GroupsHost {
  readonly history: HistoryModel<Checkpoint>;
  readonly lane: Lane;
  readonly inFlight: RunsInFlight;
  readonly standings: Standings;
  readonly holds: ViewHolds;
  readonly steps: Steps;
  readonly notRestored: NotRestoredReport;
  isDisposed(): boolean;
  tasks(): RunTasks | undefined;
  observer(): RunObserver | undefined;
  /** The group is over: what a run of it replaced the scene with stays (`isDone`), or is taken back. */
  sceneReplaced(run: number, isDone: boolean): void;
}

export class Groups {
  readonly #host: GroupsHost;
  /** Aborts the open group's finish work when the runner stops (plugin › Lifecycle): a stop does not wait on it. */
  #abort: AbortController | undefined;
  #open: { readonly finish: (failed: boolean) => void; readonly done: Promise<unknown> } | undefined;
  /** What the group just taken back could not bring back: its answer says it. */
  #lost: readonly NotRestored[] = [];
  /** The open group's run id: its runs are its tasks' children. */
  #run: number | undefined;
  /** The manager's `groupHooks`: a group is one checkpoint and one step (plugin › History, Groups). */
  readonly hooks: CommandGroupHooks;

  constructor(host: GroupsHost) {
    this.#host = host;
    const { history, lane, inFlight, standings, holds, steps, notRestored } = host;
    this.hooks = {
      // a disposed plugin opens no group, as it starts no run (plugin › Lifecycle): no checkpoint, no transaction
      begin: (label, options) =>
        host.isDisposed()
          ? Promise.reject(pluginDisposed())
          : new Promise<void>((started, failed) => {
              let finish!: (failed: boolean) => void;
              const finished = new Promise<boolean>((r) => {
                finish = r;
              });
              const pressed = standings.pressedGroup((options?.scope ?? {}) as RunScope);
              const run = pressed ?? inFlight.next();
              const abort = (this.#abort = new AbortController());
              // the group's own scope (else its origin, else who asked: a person): its inner runs and engine reads judged
              // so
              const scope = (options?.scope as RunScope | undefined) ?? {
                origin: runOrigin(options as StructRunOptions),
              };
              standings.groupOpened(scope);
              this.#run = run;
              const frame = {
                run,
                command: 'group',
                scope,
                ...(pressed !== undefined ? { pressed: true as const } : {}),
              };
              host.tasks()?.begin(frame, label, undefined, true, 'group');
              host.observer()?.groupBegin();
              const view = holds.hold();
              const by = { kind: 'group', ...(pressed !== undefined ? { pressed: true as const } : {}) };
              const isApart = standings.isUnrecorded(scope);
              const work = (context: HistoryContext) =>
                lane.transaction(async () => {
                  lane.title = label;
                  lane.enter({ run, command: 'group', scope, own: scope, context });
                  started();
                  const failed = await finished;
                  if (!failed) await lane.finish(abort.signal);
                  return { failed };
                });
              const isFailed = (v: { readonly failed: boolean }) => v.failed;
              const done = (
                isApart
                  ? steps.aside((origin) =>
                      history.run(label, origin ?? by, steps.apart(work, isFailed), {
                        changed: false,
                        failed: isFailed,
                      }),
                    )
                  : history.group(label, by, work, { failed: isFailed })
              ).then(
                (o) => {
                  if (o.failed) this.#lost = notRestored.say(label);
                  view(!o.failed, !isApart);
                  if (this.#abort === abort) this.#abort = undefined;
                  lane.leave(run);
                  this.#ended(!o.failed, scope, o.step);
                  return o;
                },
                (e) => {
                  this.#lost = notRestored.say(label);
                  view(false);
                  if (this.#abort === abort) this.#abort = undefined;
                  lane.leave(run);
                  this.#ended(false, scope);
                  throw e;
                },
              );
              done.catch(failed);
              this.#open = { finish, done };
            }),
      commit: () => this.#end(false),
      rollback: () => this.#end(true),
    };
  }

  /** The open group's run id. */
  get run(): number | undefined {
    return this.#run;
  }

  /** The plugin ends: the open group ends as failed; its end. */
  stop(): Promise<unknown> | undefined {
    const group = this.#open;
    this.#open = undefined;
    group?.finish(true);
    this.#abort?.abort(pluginDisposed());
    return group?.done;
  }

  async #end(failed: boolean) {
    const group = this.#open;
    this.#open = undefined;
    if (!group) return;
    group.finish(failed);
    await group.done;
  }

  /** A group's end: what it held delivered (committed) or dropped, then its step as a `history` occurrence. */
  #ended(committed: boolean, scope: RunScope, step?: { readonly label: string }) {
    const host = this.#host;
    host.standings.groupEnded();
    if (this.#run !== undefined) {
      host.tasks()?.end(this.#run);
      host.sceneReplaced(this.#run, committed);
    }
    this.#run = undefined;
    host.lane.done();
    host.observer()?.groupEnd(committed);
    if (committed && step) host.steps.committed(step.label, scope);
  }

  /** A group's answer: beside its own error, what its rollback could not bring back. */
  async grouped<R>(outcome: Promise<RunOutcome<R>>): Promise<RunOutcome<R>> {
    const r = await outcome;
    const lost = this.#lost;
    this.#lost = [];
    if (r.ok || !lost.length) return r;
    const { message, data } = withLost(r.message, r.detail?.data, lost);
    return { ...r, message, detail: { code: r.detail?.code ?? 'struct.history.not-restored', ...r.detail, data } };
  }
}
