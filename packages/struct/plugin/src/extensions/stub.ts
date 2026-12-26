/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lazy extension's stub (plugin › Extensions › Lazy): its commands registered as proxies before it loads (listed,
// keyed, run: every way in loads it first, ui's commands §4.2.1), and what it brings when it loads checked against
// what it declared (a command, behavior, format, prefix or session kind it did not declare fails the load; a declared
// command missing does too).

import type { StateTransformer } from '@molstar/core/state';
import type { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { standsFor } from '../commands/adapter.js';
import type { StructCommand, StructCommandContext } from '../commands/types.js';
import { kindOfTransformer } from '../session/kinds.js';
import { builtInTransformers } from '../session/transformers.js';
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

/**
 * The cells its formats' readers make, which its stub does not name among its session kinds: a session holding one would
 * open without loading the part. Read from the readers it registered (`DataFormatProvider.transformers`); the engine's
 * own transformers are known without it.
 */
export function formatKindsProblem(
  stub: LazyStructExtension,
  ext: StructExtension,
  registered: readonly { readonly name: string; readonly provider: Pick<DataFormatProvider, 'transformers'> }[],
): string | undefined {
  const own = new Set((ext.formats ?? []).map((f) => f.id));
  const made = (mine: boolean) =>
    registered
      .filter((f) => own.has(f.name) === mine)
      .flatMap((f): readonly StateTransformer[] => f.provider.transformers ?? []);
  const known = new Set([...builtInTransformers(), ...made(false)]);
  const kinds = made(true)
    .filter((t) => !known.has(t))
    .map((t) => kindOfTransformer(t.id) ?? t.id.replace('.', ':'));
  return undeclared('session kinds (its formats’ cells)', kinds, stub.stub.session?.kinds);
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

/** A failed load as the run's error: its code and message. */
export function loadFailed(r: { code: string; message: string }): Error {
  return Object.assign(new Error(r.message), { code: r.code });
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
  standsFor(definition, () => loaded ?? stub);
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
