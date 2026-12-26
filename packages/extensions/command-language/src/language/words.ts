/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import { vmdColor } from './colors.js';
import { DialectFacts, type DialectImpl } from './dialect.js';
import { fail, type Span } from './diagnostics.js';
import type { CompileState } from './env.js';
import { type Dialect, DialectNames, type Sel } from './ir.js';
import type { CommandHelp, ParamSpec } from './table.js';

// Words added from outside (_spec §4.5): selections and values in a selection's text, commands beside a dialect's own.
// A command written as text is compiled where it is used, its `$name` replaced first: a selection by a name bound to
// what it selects, a number, a color or a boolean by its checked value, a text only inside quotes and only where it
// cannot end them. So an argument is never read as a command.

/** An argument's kind where it is required; a number, a boolean or `{ text }` its default. */
export type WordArg = 'selection' | 'number' | 'text' | 'color' | number | boolean | { readonly text: string };

/** A command added: its text in `language`, or a function the host calls. */
export interface CommandWord {
  readonly name: string;
  readonly about: string;
  readonly aliases?: readonly string[];
  readonly examples?: readonly string[];
  readonly args?: Readonly<Record<string, WordArg>>;
  readonly run: string | ((args: never, plugin: never) => unknown);
  readonly language: Dialect;
}

/** The words the host has besides the dialects' own. */
export interface ScriptWords {
  /** The atoms saved by name where the text runs, each a part for the objects it has atoms in. */
  names(objects: readonly { readonly name: string }[]): ReadonlyMap<string, Sel>;
  /** What a selection's text in the dialect may use; `object`: the one it is compiled for (`Sel.live`). */
  selection(dialect: Dialect, object?: string): LanguageWords;
  /**
   * ChimeraX's text (`chimerax: #1/A`) on an object, without one on the first loaded; undefined where it names structures
   * by their numbers and the script has yet to load them (`objects`: what it knows by then).
   */
  chimerax(
    text: string,
    objects: readonly string[],
    object?: string,
    /** The Console's names. */
    resolveName?: (name: string) => Expression | undefined,
  ): Expression | undefined;
  /** Whether a text the dialect does not read is ChimeraX's, and of atoms that are there. */
  readsAsChimeraX(text: string): boolean;
  /** A command by its name, where the dialect may use it. */
  command(dialect: Dialect, name: string): CommandWord | undefined;
  /** What a name in PyMOL's text means when no word, selection or object has it (Mol*'s keywords). */
  keyword(name: string): Expression | undefined;
  /** For completion and `help`: each word with its line. */
  readonly selections: (
    dialect: Dialect,
  ) => readonly { readonly name: string; readonly about: string /** Mol*'s, not added. */; readonly keyword?: true }[];
  readonly commands: (dialect: Dialect) => readonly CommandWord[];
}

/** What to write for a command nothing has: the one it is nearly, or how a page adds it. */
export function unknownCommandHint(name: string, near: string | undefined): string {
  return near ? `Did you mean ${near}?` : `\`help\` lists the commands. ${howToAddCommand(name)}`;
}

function howToAddCommand(name: string): string {
  const word = /^[a-z]\w*$/i.test(name) ? name.toLowerCase() : 'mycommand';
  return `A page can add it: await plugin.targets.addWords('page', [{ name: '${word}', about: '…', args: { around: 'selection' }, run: 'zoom $around' }])`;
}

const kindOf = (a: WordArg) =>
  typeof a === 'string' ? a : typeof a === 'number' ? 'number' : typeof a === 'boolean' ? 'bool' : 'text';

/** The command's arguments as a dialect's table has them. */
export function wordParams(word: CommandWord): ParamSpec[] {
  return Object.entries(word.args ?? {}).map(([name, a]) => ({
    name,
    kind: kindOf(a),
    ...(typeof a === 'string' ? {} : { optional: true }),
  }));
}

export function wordHelp(word: CommandWord, dialect: Dialect): CommandHelp & { readonly params: readonly ParamSpec[] } {
  const params = wordParams(word);
  const args = params.map((p) => (p.optional ? `[${p.name}]` : p.name)).join(DialectFacts[dialect].separator);
  return {
    name: word.name,
    summary: word.about,
    usage: args ? `${word.name} ${args}` : word.name,
    params,
    examples: word.examples ?? [],
  };
}

/** `help`'s line for an added word, a command or a selection's. */
export function helpWord(words: ScriptWords | undefined, dialect: Dialect, topic: string): string | undefined {
  const command = words?.command(dialect, topic);
  if (command) {
    const h = wordHelp(command, dialect);
    return `${h.usage}: ${h.summary}${h.examples.length ? ` Example: ${h.examples[0]}` : ''}`;
  }
  const word = words?.selections(dialect).find((w) => w.name.toLowerCase() === topic.toLowerCase());
  return word && `${word.name}: ${word.about} (in a selection)`;
}

/** `help`'s list of what was added; empty without any. */
export function helpAdded(words: ScriptWords | undefined, dialect: Dialect): string {
  const names = [
    ...(words?.commands(dialect) ?? []),
    ...(words?.selections(dialect) ?? []).filter((w) => !w.keyword),
  ].map((w) => w.name);
  return names.length ? ` Added: ${[...new Set(names)].join(', ')}.` : '';
}

/** An argument as typed and where; none: its default. */
export interface GivenArg {
  readonly text: string;
  readonly at: Span;
}

/** An argument read by its kind. */
export type WordValue =
  | { readonly kind: 'selection'; readonly text: string; readonly sel: Sel }
  | { readonly kind: 'number'; readonly text: string; readonly value: number }
  | { readonly kind: 'bool'; readonly text: string; readonly value: boolean }
  | { readonly kind: 'color'; readonly text: string; readonly value: number }
  | { readonly kind: 'text'; readonly text: string; readonly value: string };

/** The arguments read by their kinds, before anything of the word runs. */
export function readArgs(
  word: CommandWord,
  given: ReadonlyMap<string, GivenArg>,
  dialect: DialectImpl,
  state: CompileState,
  at: Span,
): Map<string, WordValue> {
  const out = new Map<string, WordValue>();
  for (const [name, a] of Object.entries(word.args ?? {})) {
    const g = given.get(name);
    if (!g) {
      if (typeof a === 'string') {
        fail('argument', `${word.name} needs ${name}.`, at, `Usage: ${wordHelp(word, dialect.id).usage}.`);
      }
      if (typeof a === 'number') out.set(name, { kind: 'number', text: String(a), value: a });
      else if (typeof a === 'boolean') out.set(name, { kind: 'bool', text: a ? '1' : '0', value: a });
      else out.set(name, { kind: 'text', text: a.text, value: a.text });
      continue;
    }
    const text = g.text.trim();
    switch (kindOf(a)) {
      case 'selection':
        out.set(name, { kind: 'selection', text, sel: dialect.selection(text, state, g.at) });
        break;
      case 'number': {
        const value = Number(text);
        if (!text || !Number.isFinite(value)) fail('argument', `${name} is a number, not '${text}'.`, g.at);
        out.set(name, { kind: 'number', text: String(value), value });
        break;
      }
      case 'bool': {
        const on = /^(1|on|true|yes)$/i.test(text);
        if (!on && !/^(0|off|false|no)$/i.test(text)) {
          fail('argument', `${name} is on or off, not '${text}'.`, g.at, 'Give 1 or 0, on or off.');
        }
        out.set(name, { kind: 'bool', text: on ? '1' : '0', value: on });
        break;
      }
      case 'color': {
        const value = dialect.color(text);
        if (value === undefined) fail('argument', `'${text}' is not a ${DialectNames[dialect.id]} color.`, g.at);
        out.set(name, { kind: 'color', text, value });
        break;
      }
      default:
        out.set(name, { kind: 'text', text: g.text, value: g.text });
    }
  }
  return out;
}

/** The name a selection argument is bound to in the text: no text a person writes has it. */
const boundName = (arg: string) => `_arg_${arg.toLowerCase()}`;

/**
 * The word's text with its arguments in, and the selections by the names they are bound to. A `$name` no argument has
 * is VMD's own variable in its text, an error in PyMOL's.
 */
export function wordText(
  word: CommandWord,
  values: ReadonlyMap<string, WordValue>,
  at: Span,
): { readonly text: string; readonly bound: ReadonlyMap<string, Sel> } {
  const source = word.run as string;
  const bound = new Map<string, Sel>();
  let quote: string | undefined;
  let text = '';
  for (let i = 0; i < source.length; i++) {
    const c = source[i];
    if (c === '\\' && i + 1 < source.length) {
      text += c + source[++i];
      continue;
    }
    if (quote) {
      if (c === quote) quote = undefined;
    } else if (c === '"' || (c === "'" && word.language !== 'vmd')) quote = c;
    const m = c === '$' ? /^\$(?:([A-Za-z]\w*)|\{([A-Za-z]\w*)\})/.exec(source.slice(i)) : null;
    if (!m) {
      text += c;
      continue;
    }
    const name = m[1] ?? m[2];
    const v = values.get(name);
    if (!v) {
      if (word.language !== 'vmd') fail('argument', `${word.name} has no argument '${name}', which its text uses.`, at);
      text += m[0];
    } else if (quote) {
      // as typed, where nothing in it ends the quotes or is read by the language
      if (/["'\\\r\n$[\]]/.test(v.text)) {
        fail('argument', `${name} goes inside quotes here: it takes no quote, $, \\ or bracket.`, at);
      }
      text += v.text;
    } else if (v.kind === 'selection') {
      bound.set(boundName(name), v.sel);
      text += boundName(name);
    } else if (v.kind === 'color') {
      const hex = v.value.toString(16).padStart(6, '0');
      text += word.language === 'vmd' ? vmdName(v.text, name, at) : `${word.language === 'pymol' ? '0x' : '#'}${hex}`;
    } else if (v.kind === 'text') {
      fail('argument', `${word.name}'s text uses $${name}, a text, outside quotes.`, at, `Write "$${name}" in it.`);
    } else text += v.text;
    i += m[0].length - 1;
  }
  return { text, bound };
}

function vmdName(text: string, name: string, at: Span): string {
  if (/^\w+$/.test(text) && vmdColor(text) !== undefined) return text;
  return fail('argument', `${name} is a color VMD's text has no name for: '${text}'.`, at);
}
