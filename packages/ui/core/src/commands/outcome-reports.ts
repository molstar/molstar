/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who is told what came of a run (commands §4.10): the outcomes, a run's once and a refused one's, none for a command
// whose registration went.

import { type Observable, Subject } from '@molstar/core/reactive';
import type { Failure } from './failure.js';
import type { CommandRegistry } from './registry.js';
import type { RunEntry } from './run-queue.js';
import type { CommandDefinition, CommandOutcome, CommandRunOptions } from './types.js';

/** Who a settled run reports to: its command and the registration it ran under. */
type Reporter<Ctx> = Pick<RunEntry<Ctx>, 'command' | 'owner'>;

/** Whether `outcomes` tells of a run: a person's (commands §4.10). */
export const isTold = (o: CommandRunOptions) => o.origin === 'person' && !o.quiet && !o.dryRun;

export class OutcomeReports<Ctx> {
  readonly #registry: CommandRegistry<Ctx>;
  readonly #outcomes = new Subject<CommandOutcome<Ctx>>();
  /** What the last gesture was told of its refused runs: a drag that is refused is told so once, not at each frame. */
  #gestureTold: { readonly gesture: string; readonly told: Set<string> } | undefined;

  constructor(registry: CommandRegistry<Ctx>) {
    this.#registry = registry;
  }

  get outcomes(): Observable<CommandOutcome<Ctx>> {
    return this.#outcomes.asObservable();
  }

  /** An outcome with no registration behind it (a group's). */
  next(outcome: CommandOutcome<Ctx>): void {
    this.#outcomes.next(outcome);
  }

  complete(): void {
    this.#outcomes.complete();
  }

  /** The gesture is over: a next one of its name is told anew. */
  gestureEnded(gesture: string): void {
    if (this.#gestureTold?.gesture === gesture) this.#gestureTold = undefined;
  }

  /** Whether the gesture was told already that this command is refused so (§4.10); notes it. */
  toldInGesture(command: CommandDefinition<Ctx>, r: Failure, gesture: string | undefined): boolean {
    if (gesture === undefined) return false;
    if (this.#gestureTold?.gesture !== gesture) this.#gestureTold = { gesture, told: new Set() };
    const { told } = this.#gestureTold!;
    // not its words: they may name the value, another at each frame
    const key = `${command.id}|${r.code}`;
    if (told.has(key)) return true;
    told.add(key);
    return false;
  }

  /** A person's run refused before it started, told (commands §4.10); `shown`: where it was asked says it itself. */
  refused(command: CommandDefinition<Ctx>, r: Pick<Failure, 'code' | 'message'>, shown?: boolean): void {
    const { code, message } = r;
    const open = shown ? { open: true } : {};
    this.report(
      { command, owner: this.#registry.ownerOf(command) },
      code === 'aborted'
        ? { kind: 'cancelled', command }
        : code === 'blocked'
          ? { kind: 'blocked', command, message, ...open }
          : { kind: 'failed', command, message, code, ...open },
    );
  }

  /** What came of a run, while its command is registered as it was. */
  report(run: Reporter<Ctx>, outcome: CommandOutcome<Ctx>): void {
    // Its registration went while it ran: there is no one to tell.
    if (!run.owner || this.#registry.ownerOf(run.command) !== run.owner) return;
    this.#outcomes.next(outcome);
  }
}
