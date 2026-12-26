/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The registration adapter (plugin › Commands): a `StructCommand` as ui's `CommandDefinition`. Its `needs` folded into
// `when` (`struct.command.needs-missing`), its `run` through the runner (the effect's path, the guards), its typed args
// narrowed; the plugin-only fields stay on the Struct* definition, which `definitionOf` finds again.

import { type Field, fieldsOf } from '@molstar/ui/commands/fields';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { paramField } from '@molstar/ui/forms/param-fields';
import { codeMessage } from '../reporting/codes.js';
import { readStructures, saysAll, soleStructure } from './structure-format.js';
import type { CommandRunner } from './runner.js';
import type { StructCommand, StructCommandContext, StructRunOptions } from './types.js';

const Source = new WeakMap<CommandDefinition<StructCommandContext>, StructCommand>();
/** What a lazy part's proxy stands for now: its stub, then the loaded command. */
const StandsFor = new WeakMap<object, () => CommandDefinition<StructCommandContext>>();

/** `proxy` is read as what `now` gives, by `definitionOf` too. */
export function standsFor(proxy: object, now: () => CommandDefinition<StructCommandContext>): void {
  StandsFor.set(proxy, now);
}

/** The Struct* definition a registered ui definition was made from (the conformance suite reads the effect, `safe`). */
export function definitionOf(def: CommandDefinition<StructCommandContext>): StructCommand | undefined {
  return Source.get(StandsFor.get(def)?.() ?? def);
}

/** One of what a command's `params` says without a context, as its field; none when it has none or needs a context. */
function fieldOf(params: NonNullable<StructCommand['params']>, name: string): Field | undefined {
  try {
    const param = params(undefined as never, {})[name];
    return param && fieldsOf({ [name]: param }, paramField)[name];
  } catch {
    return undefined;
  }
}

/** What a param of each name is, unless its command says otherwise: of which kinds, and the format that reads it. */
const Conventions: Readonly<Record<string, { readonly kinds: readonly string[]; readonly format: string }>> = {
  target: { kinds: ['value'], format: 'target' },
  structure: { kinds: ['text', 'value'], format: 'structure' },
  reference: { kinds: ['text'], format: 'structure' },
  ref: { kinds: ['text'], format: 'node' },
  node: { kinds: ['text'], format: 'node' },
  volume: { kinds: ['text'], format: 'node' },
};

/**
 * The params' conventions as formats unless the command says otherwise (plugin › Commands, The adapter): a param named
 * `target` that is a free value (a `TargetInput`) reads as the `target` format, the sentence's field completed and
 * checked by the target reader; one named `structure` or `reference` as the `structure` format, a loaded structure by
 * its name; `ref`, `node`, `volume` as `node`, anything of the scene by what the scene calls it.
 */
export function conventionFields(def: Omit<StructCommand, 'run'>): CommandDefinition<StructCommandContext>['fields'] {
  const { params, fields } = def;
  if (!params) return fields;
  let names: string[];
  try {
    names = Object.keys(params(undefined as never, {}));
  } catch {
    // (one that needs a context has no convention)
    return fields;
  }
  const read = names.flatMap((name) => {
    const { kinds, format } = (Object.hasOwn(Conventions, name) && !fields?.[name] && Conventions[name]) || {};
    return format && kinds?.includes(fieldOf(params, name)?.kind ?? '') ? [[name, { format }] as const] : [];
  });
  return read.length ? { ...fields, ...Object.fromEntries(read) } : fields;
}

/** Whether a command's param may be left out; what its `params` cannot say without a context counts as needed. */
function isOptional(params: NonNullable<StructCommand['params']>, name: string): boolean {
  return !!fieldOf(params, name)?.optional;
}

/** The need of a command that acts on a loaded structure (plugin › Commands, The adapter): read at run time. */
export const LoadedStructure = 'loaded-structure';
/**
 * The need of a command that acts on anything loaded (a structure, a volume, a shape, a list: plugin › Selection › A
 * selection of any kind): read at run time.
 */
export const LoadedAnything = 'loaded';

/** The scene's roots (plugin › Commands, The adapter): none without the scene feature. */
function rootsOf(ctx: StructCommandContext): readonly { kind: string }[] | undefined {
  return (ctx.models as { scene?: { roots: { value: readonly { kind: string }[] } } }).scene?.roots.value;
}

/**
 * A command's `priority` that is `priority` while nothing is loaded and 0 after (plugin › Commands, Priority): the
 * loads first in an empty viewer's command menu.
 */
export function whileNothingLoaded(priority: number): (ctx: StructCommandContext) => number {
  return (ctx) => (rootsOf(ctx)?.length ? 0 : priority);
}

/**
 * A command that needs a loaded structure (`needs: ['loaded-structure']`) cannot run while none is (EC-6): "Nothing is
 * loaded.", or "No structure is loaded." beside a volume; then its own `when`.
 */
function structureLoaded(
  when: StructCommand['when'],
  any: boolean,
  isOnItsWay: () => boolean,
): NonNullable<CommandDefinition<StructCommandContext>['when']> {
  const code = 'struct.command.nothing-loaded';
  return (ctx, given) => {
    const roots = rootsOf(ctx);
    // what the first load brings is waited for (plugin › Loading › A load under way)
    if (roots && !roots.some((n) => any || n.kind === 'structure') && !(!any && isOnItsWay()))
      return { message: roots.length ? 'No structure is loaded.' : codeMessage(code), code };
    return when ? when(ctx, given) : true;
  };
}

/** `def` as ui's definition; `composed(id)` says whether a feature or an extension is composed. */
export function toDefinition(
  def: StructCommand,
  runner: CommandRunner,
  composed: (id: string) => boolean,
): CommandDefinition<StructCommandContext> {
  const {
    run: _run,
    dryRun,
    needs,
    safe: _safe,
    reshapesScene: _reshapesScene,
    view: _view,
    coalesce: _coalesce,
    addsUp: _addsUp,
    record: _record,
    queues: _queues,
    replacesData: _replacesData,
    usesCanvas: _usesCanvas,
    before: _before,
    unchanged: _unchanged,
    loads: _loads,
    nothing: _nothing,
    replacesScene: _replacesScene,
    ...given
  } = def;
  // while a canvas is made, what refuses for want of a view alone can be pressed: its run waits for it, and asks again
  // then what cannot be asked before (plugin › Commands › Runner, The canvas's making)
  const { when, check } = given;
  const base: typeof given = {
    ...given,
    ...(when
      ? {
          when: (ctx, args) => {
            const can = when(ctx, args);
            return can !== true && runner.awaitsCanvas(def, args ?? {}, ctx) ? true : can;
          },
        }
      : {}),
    ...(when && check ? { check: (args, ctx) => (when(ctx, args) === true ? check(args, ctx) : undefined) } : {}),
  };
  const missing = needs?.filter((n) => n !== LoadedStructure && n !== LoadedAnything && !composed(n)) ?? [];
  const code = 'struct.command.needs-missing';
  // read once, when first wanted (an open, a row): building every command's params at registration costs creation
  let fields: CommandDefinition<StructCommandContext>['fields'] | null | undefined;
  const fieldsOf = () => (fields === undefined ? (fields = conventionFields(base) ?? null) : fields) ?? undefined;
  const run = runner.wrap(def);
  const out: CommandDefinition<StructCommandContext> = {
    ...base,
    ...(missing.length
      ? {
          when: () => ({
            message: codeMessage(code, { id: def.id, needs: missing.join(', ') }),
            code,
            data: { needs: missing },
          }),
        }
      : needs?.includes(LoadedStructure)
        ? { when: structureLoaded(base.when, false, () => runner.loads.isAny) }
        : needs?.includes(LoadedAnything)
          ? { when: structureLoaded(base.when, true, () => false) }
          : {}),
    run: (args, ctx, signal, options) => {
      // (read before it runs: what it does may take one of them away)
      const all = saysAll((args as { target?: unknown }).target, ctx);
      const r = run(readStructures(args as object, ctx), ctx, signal, options as StructRunOptions | undefined);
      // (no tick of its own where it says nothing: the order of a host's runs)
      return all ? r.then((told) => (told?.message ? { ...told, message: `${told.message}; ${all}` } : told)) : r;
    },
    ...(dryRun
      ? {
          dryRun: (args, ctx, signal, options) =>
            runner.dry(
              def,
              readStructures(args as object, ctx),
              ctx,
              { ...(options as StructRunOptions), signal },
              (c, o) => dryRun(args, c, signal, o),
            ),
        }
      : {}),
  };
  if (base.params) {
    Object.defineProperty(out, 'fields', { get: fieldsOf, enumerable: true });
    // a command that needs a `structure` starts at the one loaded, when one is, however it is started (ui's commands §2.5);
    // where it may be left out, the command's own rule says which (the current ones, the one shown)
    const own = base.defaults;
    let needed: boolean | undefined;
    const needsStructure = () =>
      (needed ??= fieldsOf()?.structure?.format === 'structure' && !isOptional(base.params!, 'structure'));
    out.defaults = (ctx) => {
      const values = own?.(ctx) ?? {};
      if (values.structure !== undefined || !needsStructure()) return values;
      const sole = soleStructure(ctx);
      return sole === undefined ? values : { ...values, structure: sole };
    };
  }
  // a picture read when drawn (a lazily painted thumbnail) stays a getter
  const thumbnail = Object.getOwnPropertyDescriptor(def, 'thumbnail');
  if (thumbnail?.get) Object.defineProperty(out, 'thumbnail', { get: thumbnail.get, enumerable: true });
  Source.set(out, def);
  return out;
}
