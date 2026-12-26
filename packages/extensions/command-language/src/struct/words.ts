/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { NamedSelection, Ref, RunWord, Target, WordRunContext } from '@molstar/struct-plugin';
import type { StructExtensionContext } from '@molstar/struct-plugin';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { type Command, type Dialect, DialectNames, type Sel, type SelPart } from '../language/ir.js';
import { DialectImpls } from '../language/script.js';
import type { CommandWord, ScriptWords } from '../language/words.js';
import type { ExecResult } from '../language/script.js';
import { Nowhere, selectionOn } from '../language/selection.js';
import { HostFailure, type Ops } from './ops.js';

// The words added to the plugin (plugin › Targets › Added words) as the command language reads them (_spec §4.5), and a
// function's call: its commands run in the script's group, so it has that run's rights and is part of its one step.

interface Models {
  readonly selection?: { readonly named: { readonly value: readonly NamedSelection[] } };
}

/** Commands a dialect has itself, said once a word. */
const said = new WeakSet<object>();

/** The plugin's words now; `refOf`: an object's structure. */
export function scriptWords(ctx: StructExtensionContext, refOf: (object: string) => Ref | undefined): ScriptWords {
  const { targets } = ctx;
  const readIn = (w: { languages?: readonly string[] }, d: Dialect) => !w.languages || w.languages.includes(d);
  const runs = targets.words.map(({ word }) => word).filter((w): w is RunWord => 'run' in w);
  for (const w of runs) {
    if (said.has(w)) continue;
    said.add(w);
    for (const impl of Object.values(DialectImpls)) {
      if (!readIn(w, impl.id) || !impl.has(w.name)) continue;
      ctx.report({
        code: 'struct.compose.duplicate-word',
        severity: 'warning',
        message: `The added command '${w.name}' never runs in ${DialectNames[impl.id]}'s text, which has its own. Take another name, or leave ${impl.id} out of \`languages\``,
        source: 'command-language',
      });
    }
  }
  const commandOf = (w: RunWord): CommandWord =>
    ({ ...w, language: (w.language ?? 'pymol') as Dialect }) as CommandWord;
  return {
    names: (objects) =>
      new Map(
        ((ctx.models as Models).selection?.named.value ?? []).map(({ name, target }): [string, Sel] => {
          const only = Array.isArray(target.structures) ? target.structures : undefined;
          const parts = objects.flatMap(({ name: object }): SelPart[] => {
            const ref = refOf(object);
            if (ref === undefined || (only && !only.includes(ref))) return [];
            try {
              return [{ scope: { object }, molql: targets.compile(target.select, ref) as Expression }];
            } catch {
              // of a session this plugin cannot read: nothing here
              return [];
            }
          });
          return [name, { text: name, dialect: 'pymol', parts: [...parts, Nowhere] }];
        }),
      ),
    selection: (dialect, object) =>
      targets.wordsOf(
        dialect,
        targets.keywords.map((k) => k.name),
        object === undefined ? undefined : refOf(object),
      ),
    chimerax(text, objects, object, resolveName) {
      const names = resolveName as Parameters<typeof targets.compileQuery>[3];
      const compile = (ref?: Ref) => targets.compileQuery(text, 'chimerax', ref, names) as Expression;
      const own = object === undefined ? undefined : refOf(object);
      if (own !== undefined) return compile(own);
      const open = objects.flatMap((o) => refOf(o) ?? []);
      // a structure the script is still to open: its number and what is selected in it are known when it is there
      if (open.length === objects.length && open.length) return compile(open[0]);
      const later = /#(?!#)/.test(text)
        ? 'numbers'
        : /(^|[^\w@:/-])sel(?![\w>=<!])/i.test(text)
          ? 'selection'
          : undefined;
      if (later === 'selection' && open.length) return compile(open[0]);
      return later ? undefined : compile(open[0]);
    },
    readsAsChimeraX: (text) => targets.readsAsChimeraX(text),
    command(dialect, name) {
      const word = targets.word(name)?.word;
      return word && 'run' in word && readIn(word, dialect) ? commandOf(word) : undefined;
    },
    keyword: (name) => targets.keywordExpression(name) as Expression | undefined,
    selections: (dialect) => [
      ...targets.words.filter(({ word }) => !('run' in word) && readIn(word, dialect)).map(({ word }) => word),
      ...(dialect !== 'vmd'
        ? targets.keywords
            .filter((k) => !targets.word(k.name) && targets.keywordExpression(k.name))
            .map((k) => ({ name: k.name, about: k.description, keyword: true as const }))
        : []),
    ],
    commands: (dialect) => runs.filter((w) => readIn(w, dialect) && !DialectImpls[dialect].has(w.name)).map(commandOf),
  };
}

/** What a function word is given of the plugin beside its commands. */
export interface AddedPort {
  readonly words: ScriptWords;
  readonly models: WordRunContext['models'];
  readonly targets: WordRunContext['targets'];
  readonly signal: AbortSignal;
  /** A line of the log. */
  readonly warn: (text: string) => void;
  readonly calls: StructExtensionContext['runs']['calls'];
  /** Whether a command reads or saves, changing nothing. */
  readonly reads: (id: string) => boolean;
  /** What the run waits for now, on its task; none: nothing. */
  readonly waits: (text?: string) => void;
}

/** A selection argument as a target: what it selects now, in the structures it names. */
function targetOf(sel: Sel, ops: Ops, arg: string): Target {
  const scoped = sel.parts.filter((p) => p.scope !== 'others');
  const others = sel.parts.find((p) => p.scope === 'others');
  if (!scoped.length && !sel.live) return { select: { expression: others!.molql as never }, label: sel.text } as Target;
  const where = ops.where(sel);
  if (where.length > 1) {
    throw new HostFailure(
      `'${sel.text}' names atoms in ${where.length} structures: ${arg} takes one structure's, or a selection without a name.`,
    );
  }
  const object = where[0]?.object ?? (scoped[0]?.scope as { object: string })?.object ?? ops.objects()[0]?.name;
  // nothing is loaded
  if (object === undefined) return { select: { expression: others!.molql as never }, label: sel.text } as Target;
  const expression = selectionOn(sel, object) as never;
  return { structures: [ops.ref(object)], select: { expression }, label: sel.text } as Target;
}

/** Functions one plugin may have in one another. */
const MaxCalls = 16;
/** The functions running, by their plugin's targets. */
const running = new WeakMap<object, number>();

/** After this long the log says which word the other commands wait for. */
const SlowMs = 10_000;

/** Calls an added function; what it returns as text is what the command says. */
export async function callWord(
  ops: Ops,
  port: AddedPort,
  cmd: Extract<Command, { kind: 'call' }>,
): Promise<ExecResult> {
  const args: Record<string, unknown> = {};
  for (const [name, v] of cmd.args) {
    if (v.kind === 'selection') args[name] = targetOf(v.sel, ops, name);
    else args[name] = v.kind === 'color' ? `#${v.value.toString(16).padStart(6, '0')}` : v.value;
  }
  const calls = running.get(port.targets) ?? 0;
  if (calls >= MaxCalls) throw new HostFailure(`'${cmd.name}' runs itself, ${MaxCalls} times over.`);
  const failed: string[] = [];
  let over = false;
  let changed = false;
  const plugin: WordRunContext = {
    commands: {
      run: (async (id: string, a: object = {}, options?: object) => {
        if (over) {
          const message = `'${cmd.name}' has ended: what its function runs is awaited in it`;
          return { ok: false, code: 'cancelled', message };
        }
        const r = await ops.outcome(id, a, options);
        if (r.ok && r.result.changed !== false && !port.reads(id)) changed = true;
        // a failed command is said even where the function does not look
        if (!r.ok) failed.push(`${id}: ${r.message}`);
        return r;
      }) as never,
    },
    models: port.models,
    targets: port.targets,
    signal: port.signal,
  };
  const slow = setTimeout(
    () =>
      port.warn(
        `'${cmd.name}' still runs, and other commands wait for it. If its function awaits the page's own plugin it never ends: use the \`plugin\` the function is given. Stop ends it`,
      ),
    SlowMs,
  );
  let stop = () => {};
  port.waits(`waits for ${cmd.name}`);
  running.set(port.targets, calls + 1);
  try {
    // a stop ends the call whatever the function does
    const stopped = new Promise<never>((_, reject) => {
      stop = () => reject(new HostFailure('Stopped.'));
      if (port.signal.aborted) stop();
      port.signal.addEventListener('abort', stop);
    });
    const said = await Promise.race([port.calls(() => cmd.run(args as never, plugin as never)), stopped]);
    return {
      ok: true,
      changed,
      did: typeof said === 'string' && said ? said : `Ran ${cmd.name}.`,
      ...(failed.length ? { warnings: failed } : {}),
    };
  } finally {
    over = true;
    running.set(port.targets, running.get(port.targets)! - 1);
    clearTimeout(slow);
    port.waits();
    port.signal.removeEventListener('abort', stop);
  }
}
