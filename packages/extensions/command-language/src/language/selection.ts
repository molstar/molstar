/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { compileScript } from '@molstar/struct-query-language/compile';
import { MolScriptBuilder as B } from '@molstar/struct-query-language/language/builder';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import { fail, nearest, type Span } from './diagnostics.js';
import type { CompileState } from './env.js';
import { type Dialect, DialectNames, type Sel, type SelPart } from './ir.js';
import { UnknownWordError } from '@molstar/struct-query-language/transpilers/words';

// Selections (_spec §4.3): text through query-language, with PyMOL's objects and named selections. Objects are
// structures: a text that names some is compiled once per named object, its name meaning "everything" there and the
// others "nothing", and once for `others` (every structure it names no part for), so each part is plain MolQL on one
// structure. Named selections are inlined when used: a name means what it selected when it was defined.

const All = B.struct.generator.all();
const Empty = B.struct.generator.empty();
/** No structure but those a selection has a part for. */
export const Nowhere: SelPart = { scope: 'others', molql: Empty };

type Scope = SelPart['scope'];

/** The part of a selection for a scope: its own, else its `others` (which covers every structure it does not name). */
function partFor(sel: Sel, scope: Scope, object?: string): Expression {
  if (sel.live && object !== undefined) return sel.live(object);
  if (scope !== 'others') {
    const own = sel.parts.find((p) => p.scope !== 'others' && p.scope.object === scope.object);
    if (own) return own.molql;
  }
  return sel.parts.find((p) => p.scope === 'others')?.molql ?? Empty;
}

const sameObject = (a: string, b: string) => a.toLowerCase() === b.toLowerCase();

/** Why a selection did not read: the transpiler's first line. */
function messageOf(e: unknown): string {
  const m = e instanceof Error ? e.message : String(e);
  return m.split('\n')[0];
}

/**
 * `chimerax: …` in another dialect: ChimeraX's selection, another on each object where it names them by number or reads
 * the selection; undefined for any other text.
 */
function chimeraxSelection(source: string, dialect: Dialect, at: Span, state?: CompileState): Sel | undefined {
  const text = /^chimerax:\s*(.*)$/is.exec(source)?.[1];
  if (text === undefined && /(^|\W)chimerax:/i.test(source))
    return fail(
      'selection',
      "'chimerax:' starts the whole selection, not a part of it.",
      at,
      `Write all of it in one language, "chimerax: /A:45 | :46", or name a part first: select part, "chimerax: /A:45".`,
    );
  if (text === '') return fail('selection', "No selection after 'chimerax:'.", at, "Give one: 'chimerax: /A:45'.");
  if (!text || !state?.words) return undefined;
  return { ...chimeraxText(text, state, at), text: source, dialect };
}

/** ChimeraX's selection as its own commands have it. */
export function chimeraxText(source: string, state: CompileState, at: Span): Sel {
  const text = source.trim();
  const { words } = state;
  const objects = state.objects.map((o) => o.name);
  // a name the Console gave: what it was when the text was read, there
  const known = new Map<string, Sel | undefined>();
  const given = new Set([...state.given].filter((n) => !state.bound.has(n)));
  const nameOf = (name: string) => {
    if (!known.has(name)) known.set(name, state.bound.get(name.toLowerCase()) ?? state.name(name)?.sel);
    return known.get(name);
  };
  const read = (object?: string): Expression => {
    try {
      const resolve = (name: string) => {
        // one this script gave is in the scene once a command runs, as the atoms it was then
        if (words && object !== undefined && given.has(name.toLowerCase())) return undefined;
        const sel = nameOf(name);
        return sel && partFor(sel, object === undefined ? 'others' : { object }, object);
      };
      if (words) return words.chimerax(text, objects, object, resolve) ?? Empty;
      // no host: its objects have the numbers of their order
      const list = objects.map((name, i) => ({ name, number: i + 1, submodels: new Set([1]) }));
      const current = object === undefined ? 1 : objects.findIndex((o) => sameObject(o, object)) + 1;
      return compileScript('chimerax', text, {
        resolveName: resolve,
        models: { list, current },
        selection: () => Empty,
      });
    } catch (e) {
      const m = messageOf(e);
      const one = /#(\d+) shows one of its/.exec(m)?.[1];
      return fail('selection', state.shown(m), at, one && `#${one} is the one shown.`);
    }
  };
  // read now, so a mistake shows before anything runs
  const parts: SelPart[] = [{ scope: 'others', molql: read() }];
  return { text: state.shown(text), dialect: 'chimerax', parts, live: read };
}

/** A PyMOL selection. `at` is the argument's place, for messages. */
export function pymolSelection(text: string, state: CompileState, at: Span): Sel {
  const source = text.trim();
  if (!source) fail('argument', 'The selection is empty.', at, "Give one: 'all', 'chain A', 'resn HEM'.");
  const chimerax = chimeraxSelection(source, 'pymol', at, state);
  if (chimerax) return chimerax;
  const referenced: string[] = [];
  const reference = (object: string) => {
    if (!referenced.some((o) => sameObject(o, object))) referenced.push(object);
  };
  // what a name was when the text was compiled: a later command may give it to something else
  const known = new Map<string, { readonly sel?: Sel; readonly object?: string }>();
  const nameOf = (name: string) => {
    let k = known.get(name);
    if (!k) {
      const sel = state.bound.get(name.toLowerCase()) ?? state.name(name)?.sel;
      known.set(name, (k = sel ? { sel } : { object: state.object(name)?.name }));
    }
    return k;
  };
  let live = false;
  const resolveFor = (scope: Scope, on?: string) => (name: string) => {
    const { sel, object } = nameOf(name);
    if (sel) {
      for (const p of sel.parts) if (p.scope !== 'others') reference(p.scope.object);
      live ||= !!sel.live;
      return partFor(sel, scope, on);
    }
    if (object !== undefined) {
      reference(object);
      return scope !== 'others' && sameObject(scope.object, object) ? All : Empty;
    }
    if (name.toLowerCase() === 'sele' && state.words) {
      // PyMOL's name for what is selected now, where no `select` gave it atoms: the viewer's selection
      live = true;
      const objects = state.objects.map((o) => o.name);
      return state.words.chimerax('sel', objects, on, () => undefined) ?? Empty;
    }
    return state.words?.keyword(name);
  };
  const compile = (scope: Scope, on?: string) => {
    const words = state.words?.selection('pymol', on);
    try {
      const molql = compileScript('pymol', source, { resolveName: resolveFor(scope, on), words });
      live ||= !!words?.live;
      return molql;
    } catch (e) {
      const m = messageOf(e);
      if (e instanceof UnknownWordError) {
        if (isCommand(state, 'pymol', e.word))
          fail(
            'selection',
            `'${e.word}' is a command, not a selection.`,
            at,
            "A selection is 'chain A' or 'resn HEM'.",
          );
        const names = [...state.objects.map((o) => o.name), ...state.names.keys()];
        const near = nearest(e.word, names) ?? /Did you mean '([^']*)'/.exec(m)?.[1];
        fail(
          'no-name',
          `No object or selection is named '${e.word}'.`,
          at,
          near
            ? `Did you mean ${near}?`
            : `${names.length ? `Names: ${names.join(', ')}.` : 'Nothing is loaded or named yet.'} ${howToAdd(e, 'pymol')}`,
        );
      }
      return fail(
        'selection',
        `'${state.shown(source)}' does not read as a PyMOL selection: ${state.shown(m)}`,
        at,
        asChimeraX(source, state),
      );
    }
  };
  const others = compile('others');
  const parts: SelPart[] = referenced.map((object) => ({ scope: { object }, molql: compile({ object }) }));
  parts.push({ scope: 'others', molql: others });
  return {
    text: state.shown(source),
    dialect: 'pymol',
    parts,
    ...(live ? { live: (object: string) => compile({ object }, object) } : {}),
  };
}

/** What to write for ChimeraX's text (`/A:45`) typed as the dialect's; none: it is not that either. */
function asChimeraX(source: string, state?: CompileState): string | undefined {
  return state?.words?.readsAsChimeraX(source) ? `This is ChimeraX's: write chimerax: ${source}` : undefined;
}

const isCommand = (state: CompileState, dialect: Dialect, name: string) =>
  !!state.words?.command(dialect, name) || state.hasCommand(dialect, name);

/** What to write for a selection typed where a command goes; none: it is not one either. */
export function asSelection(name: string, dialect: Dialect, state: CompileState, at: Span): string | undefined {
  try {
    if (dialect === 'pymol') pymolSelection(name, state, at);
    else vmdSelection(name, '', at, state);
  } catch {
    return undefined;
  }
  return `'${name}' is a selection: ${dialect === 'pymol' ? `select ${name}` : `mol selection {${name}}`}`;
}

/** How a page adds a word that a selection uses and nothing has. */
function howToAdd({ word, compared }: UnknownWordError, dialect: Dialect): string {
  const what = compared
    ? "values: [{ chain: 'A', residue: 45, value: 0.9 }]"
    : `select: '…'${dialect === 'pymol' ? '' : `, language: '${dialect}'`}`;
  return `A page can add it: await plugin.targets.addWords('page', [{ name: '${word.toLowerCase()}', about: '…', ${what} }])`;
}

/** What VMD's text may use beside its own words: those added, and the arguments of the added command it is of. */
function vmdWords(state: CompileState | undefined, on?: string): LanguageWords | undefined {
  const added = state?.words?.selection('vmd', on);
  if (!state?.bound.size) return added;
  let live = false;
  return {
    get live() {
      return live || !!added?.live;
    },
    get(name) {
      const sel = state.bound.get(name.toLowerCase());
      if (!sel) return added?.get(name);
      return {
        select() {
          if (sel.parts.some((p) => p.scope !== 'others'))
            throw new Error(
              `'${sel.text}' names an object, which VMD's text cannot: write it in ${DialectNames.pymol}'s`,
            );
          live ||= !!sel.live;
          return partFor(sel, 'others', on);
        },
      };
    },
    names: added?.names,
  };
}

/** A VMD selection on one molecule (VMD's selections never name molecules: the command does). */
export function vmdSelection(text: string, object: string, at: Span, state?: CompileState): Sel {
  const source = text.trim();
  if (!source) fail('argument', 'The selection is empty.', at, "Give one: 'all', 'protein', 'resname HEM'.");
  const chimerax = chimeraxSelection(source, 'vmd', at, state);
  if (chimerax) return { ...chimerax, parts: [{ scope: { object }, molql: chimerax.parts[0].molql }, Nowhere] };
  let live = false;
  const compile = (on?: string): Expression => {
    const words = vmdWords(state, on);
    try {
      const molql = compileScript('vmd', source, { words });
      live ||= !!words?.live;
      return molql;
    } catch (e) {
      const shown = state?.shown(source) ?? source;
      if (e instanceof UnknownWordError && state && isCommand(state, 'vmd', e.word))
        fail(
          'selection',
          `'${e.word}' is a command, not a selection.`,
          at,
          "A selection is 'chain A' or 'resname HEM'.",
        );
      const hint = e instanceof UnknownWordError ? howToAdd(e, 'vmd') : asChimeraX(source, state);
      return fail(
        'selection',
        `'${shown}' does not read as a VMD selection: ${state?.shown(messageOf(e)) ?? messageOf(e)}`,
        at,
        hint,
      );
    }
  };
  const molql = compile();
  return {
    text: state?.shown(source) ?? source,
    dialect: 'vmd',
    parts: [
      { scope: { object }, molql },
      { scope: 'others', molql: Empty },
    ],
    ...(live ? { live: compile } : {}),
  };
}

/**
 * A selection fixed to the objects there are now (a named selection when it is defined): each its part, and nothing
 * for objects loaded later, as PyMOL's names are the atoms they selected.
 */
export function fixedTo(sel: Sel, objects: readonly string[]): Sel {
  const { live } = sel;
  return {
    ...sel,
    parts: [
      ...objects.map((object): SelPart => ({ scope: { object }, molql: partFor(sel, { object }) })),
      { scope: 'others', molql: Empty },
    ],
    ...(live ? { live: (on: string) => (objects.some((o) => sameObject(o, on)) ? live(on) : Empty) } : {}),
  };
}

/** The atoms of a selection that `change` leaves, wherever it is. */
export function mapped(sel: Sel, text: string, change: (molql: Expression) => Expression): Sel {
  const { live } = sel;
  return {
    ...sel,
    text,
    parts: sel.parts.map((x) => ({ ...x, molql: change(x.molql) })),
    ...(live ? { live: (object: string) => change(live(object)) } : {}),
  };
}

/** The MolQL of a selection on one object: what the host evaluates there. */
export function selectionOn(sel: Sel, object: string): Expression {
  return partFor(sel, { object }, object);
}

/** Whether a part is `nothing` for sure (MolQL's empty generator), so the host can skip its structures. */
export function isEmptyPart(molql: Expression): boolean {
  return JSON.stringify(molql) === JSON.stringify(Empty);
}
