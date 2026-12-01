/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lazy extension's stub (plugin › Extensions › Lazy): its commands registered as proxies before it loads (listed,
// keyed, run: a run loads it, then replays the call), and what it brings when it loads checked against what it
// declared (a command, behavior, format, prefix or session kind it did not declare fails the load; a declared command
// missing does too).

import type { CommandDefinition } from '@molstar/ui/commands/types';
import type { StructCommand, StructCommandContext } from '../commands/types.js';
import { kindOfTransformer } from '../session/language.js';
import type { LazyStructExtension, StructExtension } from '../spec.js';

type Def = CommandDefinition<StructCommandContext>;

const undeclared = (what: string, got: readonly string[], declared: readonly string[] | undefined) => {
  const known = new Set(declared ?? []);
  const extra = got.filter((id) => !known.has(id));
  return extra.length ? `it brings ${what} its stub does not declare: ${extra.join(', ')}` : undefined;
};

/** What the loaded extension brings that its stub did not declare (its commands apart): one line, or none. */
export function stubProblem(stub: LazyStructExtension, ext: StructExtension): string | undefined {
  if (ext.id !== stub.id) return `it loaded as "${ext.id}"`;
  const s = stub.stub;
  return (
    undeclared(
      'behaviors',
      (ext.behaviors ?? []).map((b) => b.id),
      s.behaviors?.map((b) => b.id),
    ) ??
    undeclared(
      'formats',
      (ext.formats ?? []).map((f) => f.id),
      s.formats?.map((f) => f.id),
    ) ??
    undeclared(
      'command prefixes',
      (ext.generated ?? []).map((g) => g.prefix),
      s.generated?.map((g) => g.prefix),
    ) ??
    undeclared(
      'session kinds',
      [
        ...(ext.session?.kinds ?? []).map((k) => k.kind),
        // a transformer's kind, the language's: `ns.x` is `ns:x`, the engine's `ms-plugin.x` is `x` (plugin › Session › Data)
        ...(ext.session?.transformers ?? []).map((t) => kindOfTransformer(t.id) ?? t.id.replace('.', ':')),
      ],
      s.session?.kinds,
    ) ??
    undeclared(
      'v5 translators',
      (ext.session?.translate ?? []).map((t) => t.v5),
      s.session?.v5,
    ) ??
    undeclared(
      'sequence tracks',
      (ext.sequenceTracks ?? []).map((t) => t.id),
      s.sequenceTracks?.map((t) => t.id),
    ) ??
    undeclared(
      'label lines',
      (ext.labels ?? []).map((l) => l.id),
      s.labels?.map((l) => l.id),
    )
  );
}

/** Its commands against the stub's: one it did not declare, or one declared it does not bring. */
export function commandProblem(stub: LazyStructExtension, commands: readonly StructCommand[]): string | undefined {
  const ids = commands.map((c) => c.id);
  const declared = new Map((stub.stub.commands ?? []).map((c) => [c.id, c]));
  const other = commands.filter((c) => {
    const d = declared.get(c.id);
    return d?.effect !== undefined && d.effect !== c.effect;
  });
  if (other.length)
    return `its commands' effects are not its stub's: ${other.map((c) => `${c.id} (${c.effect})`).join(', ')}`;
  const missing = (stub.stub.commands ?? []).map((c) => c.id).filter((id) => !ids.includes(id));
  return (
    undeclared(
      'commands',
      ids,
      stub.stub.commands?.map((c) => c.id),
    ) ?? (missing.length ? `its stub declares commands it does not bring: ${missing.join(', ')}` : undefined)
  );
}

/** One stub command's proxy: the stub's definition until its extension loads, the loaded one's after. */
export interface StubCommand {
  readonly id: string;
  readonly definition: Def;
  /** Points it at the loaded command's definition, or back at the stub (`undefined`: the extension went). */
  bind(loaded: Def | undefined): void;
  readonly loaded: boolean;
}

type Load = () => Promise<{ ok: true } | { ok: false; code: string; message: string }>;

/** A failed load as the run's error: its code and message. */
export function loadFailed(r: { code: string; message: string }): Error {
  return Object.assign(new Error(r.message), { code: r.code });
}

/**
 * A stub command that declares no `effect`: run beside the lane (what it runs is not known yet), it loads the
 * extension, then replays the call through the manager with the caller's own signal (a group's run joins the group, a
 * host's is the host's). A cancel while it loads (its own signal) ends it before the replay. Listed and keyed from the
 * stub, its declared `params` checked and shown as a loaded one's.
 */
export function replayDefinition(
  command: NonNullable<LazyStructExtension['stub']['commands']>[number],
  load: Load,
  replay: (id: string, args: object, options: object) => Promise<{ ok: boolean; message?: string; result?: object }>,
): Def {
  return {
    id: command.id,
    title: command.title,
    category: command.category,
    ...(command.group !== undefined ? { group: command.group } : {}),
    ...(command.shortcut !== undefined ? { shortcut: command.shortcut } : {}),
    ...(command.scope !== undefined ? { scope: command.scope } : {}),
    ...(command.icon !== undefined ? { icon: command.icon } : {}),
    ...(command.description !== undefined ? { description: command.description } : {}),
    ...(command.alias !== undefined ? { alias: command.alias } : {}),
    ...(command.priority ? { priority: command.priority } : {}),
    ...(command.params ? { params: command.params as Def['params'] } : {}),
    effect: 'view',
    async run(args, _ctx, signal, options) {
      const r = await load();
      if (!r.ok) throw loadFailed(r);
      if (signal.aborted) throw new Error('cancelled');
      const {
        signal: _,
        callerSignal,
        onProgress: __,
        ...rest
      } = (options ?? {}) as {
        signal?: AbortSignal;
        callerSignal?: AbortSignal;
        onProgress?: unknown;
      };
      const outcome = await replay(command.id, args, { ...rest, ...(callerSignal ? { signal: callerSignal } : {}) });
      if (!outcome.ok) throw new Error(outcome.message ?? `${command.title} failed`);
      return outcome.result ?? {};
    },
  };
}

/** The proxy over a stub's definition: every field the stub's until `bind`, the loaded definition's after. */
export function stubCommand(stub: Def): StubCommand {
  let loaded: Def | undefined;
  const definition = new Proxy(stub, {
    get: (target, key) => Reflect.get(loaded ?? target, key),
    has: (target, key) => Reflect.has(loaded ?? target, key),
    ownKeys: (target) => Reflect.ownKeys(loaded ?? target),
    getOwnPropertyDescriptor: (target, key) => {
      const d = Reflect.getOwnPropertyDescriptor(loaded ?? target, key);
      // a proxy reports a key its target lacks only as configurable
      return d ? { ...d, configurable: true } : undefined;
    },
  });
  return {
    id: stub.id,
    definition,
    bind(def) {
      loaded = def;
    },
    get loaded() {
      return loaded !== undefined;
    },
  };
}
