/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a command would run with (commands §2.5): the values given, offered and shared by its groups (§2.3), made whole
// and checked as a form does before its run.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type ArgsStart, completeArgs, missingArg, readFormats, startArgs, type StartSource } from './arguments.js';
import { isBlank } from './catalogue.js';
import { refusalNow, saysAll } from './definition.js';
import { type Failure, failure } from './failure.js';
import type { Fields } from './fields.js';
import { errorMessage } from './invocation-model.js';
import type { ManagerOptions } from './manager-options.js';
import type { CommandRegistry } from './registry.js';
import type { CommandArgs, CommandDefinition } from './types.js';
import { refusalOf } from './validate.js';

export class RunArguments<Ctx> {
  readonly #options: Pick<ManagerOptions<Ctx>, 'context' | 'formats' | 'readParam'>;
  readonly #registry: CommandRegistry<Ctx>;
  /** The groups' shared values the person picked, by group id. */
  readonly #shared = new State<Readonly<Record<string, string>>>({});

  constructor(options: Pick<ManagerOptions<Ctx>, 'context' | 'formats' | 'readParam'>, registry: CommandRegistry<Ctx>) {
    this.#options = options;
    this.#registry = registry;
  }

  /** The groups' shared values the person picked, by group id (the defaults are the groups'). */
  get shared(): ReadonlyState<Readonly<Record<string, string>>> {
    return this.#shared.asReadonly;
  }

  /** A group's shared value now: the person's pick, else its default; none for a group without one. */
  sharedValue(groupId: string): string | undefined {
    const g = this.#registry.groupsById().get(groupId);
    if (!g?.shared) return undefined;
    const v = this.#shared.value[groupId];
    return v !== undefined && g.shared.options.some(([o]) => o === v) ? v : g.shared.default;
  }

  /** Sets a group's shared value, for every command in it from now on. */
  setShared(groupId: string, value: string): void {
    if (this.#shared.value[groupId] !== value) this.#shared.set({ ...this.#shared.value, [groupId]: value });
  }

  /** The shared values a command gets from the groups it is in (the nearest group's wins for a name). */
  sharedFor(command: CommandDefinition<Ctx>): Record<string, string> {
    const out: Record<string, string> = {};
    for (const g of this.#registry.groupPath(command.group)) {
      const v = g.shared ? this.sharedValue(g.id) : undefined;
      if (g.shared && v !== undefined) out[g.shared.name] = v;
    }
    return out;
  }

  /**
   * What a command is offered: its groups' shared values, and what the caller offers over them; not to one that takes no
   * `params` (commands §2.5): nothing says that it knows them.
   */
  offeredTo(command: CommandDefinition<Ctx>, offered: CommandArgs | undefined): CommandArgs {
    return { ...this.sharedFor(command), ...(command.params ? offered : undefined) };
  }

  /** What a command starts with (commands §2.5), its params read as the app has them read. */
  start(command: CommandDefinition<Ctx>, source: Omit<StartSource<Ctx>, 'read'>): ArgsStart {
    const read = this.#options.readParam;
    return startArgs(command, read ? { ...source, read } : source);
  }

  /** The argument a run with nothing given is refused for (its `required`, its format, `check`): required then, for certain. */
  refusedField(command: CommandDefinition<Ctx>, takes: Fields, values: object, ctx: Ctx): string | undefined {
    try {
      const missing = missingArg(takes, values as CommandArgs);
      if (missing) return missing.field;
      const args = completeArgs(takes, values as Record<string, unknown>);
      return (
        readFormats(command, this.#options.formats, args, ctx)?.field ?? refusalOf(command.check?.(args, ctx))?.field
      );
    } catch {
      return undefined;
    }
  }

  /** The arguments a run would get now (commands §2.5); those given where it does not say what it takes, or throws. */
  now(command: CommandDefinition<Ctx>, given: CommandArgs, offers?: CommandArgs): CommandArgs {
    if (!saysAll(command)) return given;
    try {
      const offered = this.offeredTo(command, offers);
      const { takes, values } = this.start(command, { ctx: this.#options.context.value, offered, given });
      return completeArgs(takes, values);
    } catch {
      return given;
    }
  }

  /**
   * Whether a command that asks lacks a value it needs, or starts at one it refuses. A given one it refuses is none it
   * lacks: the run fails and says why (§2.5).
   */
  lacks(command: CommandDefinition<Ctx>, given: CommandArgs): boolean {
    const ctx = this.#options.context.value;
    try {
      const start = this.start(command, { ctx, offered: this.offeredTo(command, undefined), given });
      const { takes, values } = start;
      if (!takes || start.problem) return false;
      const refused = this.refusedField(command, takes, values, ctx);
      if (refused !== undefined) return given[refused] === undefined;
      const args = completeArgs(takes, values);
      return Object.entries(takes).some(
        ([name, f]) => !f.optional && !f.hidden && given[name] === undefined && isBlank(args[name]),
      );
    } catch {
      return true;
    }
  }

  /** A run's arguments (commands §2.5), then what a form asks before its run (`when`, the formats, `check`); or why not. */
  prepare(
    command: CommandDefinition<Ctx>,
    given: object,
    offered: CommandArgs | undefined,
    ctx: Ctx,
  ): { args: CommandArgs } | Failure {
    let args: Record<string, unknown>;
    try {
      const { takes, values, problem } = this.start(command, {
        ctx,
        offered: this.offeredTo(command, offered),
        given,
      });
      const wrong = problem ?? missingArg(takes, values);
      if (wrong) return { ok: false, code: 'invalid', ...wrong };
      args = completeArgs(takes, values);
    } catch (e) {
      return failure(e);
    }
    const blocked = refusalNow(command, this.#options.context, args);
    if (blocked) return { ok: false, code: 'blocked', ...blocked };
    const unread = readFormats(command, this.#options.formats, args, ctx);
    if (unread) {
      const { field, refused } = unread;
      return {
        ok: false,
        code: refused.notFound ? 'not-found' : 'invalid',
        field,
        message: refused.message,
        ...(refused.hint ? { hint: refused.hint } : {}),
        ...(refused.code ? { detail: { code: refused.code } } : {}),
      };
    }
    try {
      const problem = refusalOf(command.check?.(args, ctx));
      if (problem) return { ok: false, code: 'invalid', ...problem };
    } catch (e) {
      return { ok: false, code: 'invalid', message: errorMessage(e) };
    }
    return { args };
  }
}
