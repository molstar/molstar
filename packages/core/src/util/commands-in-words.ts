/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Area, AreaEntry } from './areas-in-words.js';
import { inCode, nameInWords, oneLine } from './line-of-words.js';

// A program's commands as areas (_spec/README.md, Areas in words), from their catalogue as data: `@molstar/ui`'s, told
// here by the little of it that is read. Written for `describe({ can })` and for a reference, which say the same.

export interface ArgumentInfo {
  readonly name: string;
  readonly label: string;
  readonly description?: string;
  readonly kind: string;
  readonly required?: true;
  readonly note?: string;
  readonly value?: unknown;
  readonly optional?: true;
  readonly format?: string;
  readonly options?: readonly { readonly value: unknown }[];
  readonly min?: number;
  readonly max?: number;
}

export interface CommandInfo {
  readonly id: string;
  readonly title: string;
  readonly description?: string;
  readonly arguments: readonly ArgumentInfo[];
  readonly unloaded?: true;
  readonly reason?: string;
}

export interface CommandWords {
  /** A line for a command that has an argument of this format. */
  readonly notes?: Readonly<Record<string, string>>;
  /** What an argument that takes any value may be, by `command.argument`, else by its name. */
  readonly values?: Readonly<Record<string, string>>;
  /**
   * How a command is run now, whole; asked where its text is, once a command. None: nothing is said of one that needs
   * something, and one that needs nothing is run bare.
   */
  readonly runs?: (command: CommandInfo) => RunWords | undefined;
  /** Other words a command is found by, by its id. */
  readonly foundBy?: Readonly<Record<string, readonly string[]>>;
  /** What runs a command, as it is written by who asks: `plugin.commands.run`. */
  readonly run?: string;
  /** Of why it cannot run now, which may name an address or a file. */
  readonly clean?: (text: string) => string;
}

/** A run as it is written, its arguments values there are (none: it needs none); or what has to be there `first`. */
export type RunWords = { readonly args?: string } | { readonly first: string };

const unique = <T>(list: Iterable<T>) => [...new Set(list)];

/** A value as it is written in code; one from a file is one line, cut, in its quotes. */
const choice = (v: unknown) => (typeof v === 'string' ? inCode(oneLine(v, 40)) : oneLine(String(v), 40));
export const choices = (list: readonly unknown[]) => list.map(choice).join(' | ');

/** The most choices that are written where an argument stands. */
const FewChoices = 7;
const Kinds: Readonly<Record<string, string>> = {
  text: 'text',
  number: 'number',
  boolean: 'boolean',
  color: 'color',
  vec3: '[x, y, z]',
  interval: '[from, to]',
};

/**
 * An argument as it is written in a call: its name, `?` after one that may be left out, and what it may be. `type`: its
 * type's text, for who has the types (none: what the catalogue says of it); `long`: how a long list of choices is told.
 */
export function argumentWords(
  a: ArgumentInfo,
  type: string | undefined,
  long: (name: string, options: readonly unknown[]) => string,
): string {
  const name = `${a.name}${a.optional ? '?' : ''}`;
  const options = a.options?.map((o) => o.value) ?? [];
  const said = type ?? a.format ?? Kinds[a.kind] ?? '';
  if (options.length > FewChoices) return `${name}: ${long(a.name, options)}`;
  const few = options.length > 1 && !/\bboolean\b/.test(said) ? choices(options) : '';
  // (one of several, each with its own params)
  const short = few && a.kind === 'mapped' ? `{ name: ${few} }` : few;
  const from0 = /from 0/.test(a.description ?? '') ? 'number from 0' : '';
  const isUnion = /['{]/.test(said) && said.length <= 160;
  const text = short || from0 || (type === undefined || isUnion ? said : '');
  return `${name}${text ? `: ${text}` : ''}`;
}

const someOf = (_: string, options: readonly unknown[]) =>
  `${choices(options.slice(0, 4))} | … (${options.length}, described by its command)`;

/** What a form's catalogue says of a field that starts empty: where else to look. */
const FormNote = /^Starts empty: /;

/** A command made for one preset, one style, one name: its value is told at the command that takes them all. */
export function isOneOf(id: string, ids: ReadonlySet<string>): boolean {
  const [area, verb, ...rest] = id.split('.');
  return rest.length > 0 && ids.has(`${area}.${verb}`);
}

const own = <T>(all: Readonly<Record<string, T>>, name: string): T | undefined =>
  Object.hasOwn(all, name) ? all[name] : undefined;

/** What a run is refused without, or would act on nothing without. */
export const neededBy = (c: CommandInfo): ArgumentInfo[] =>
  c.arguments.filter((a) => a.required || (!a.optional && FormNote.test(a.note ?? '')));

/** The line that runs a command, whole: it is copied as it stands. */
export const runLine = (run: string, id: string, args?: string) =>
  `await ${run}(${inCode(id)}${args ? `, ${args}` : ''})`;

function commandEntry(c: CommandInfo, words: CommandWords): AreaEntry {
  const { notes = {}, values = {}, runs, foundBy = {}, run, clean = (t) => t } = words;
  const args = c.arguments;
  const each = (a: ArgumentInfo) => {
    // (a default that is a text may be somebody's: a file's name, an address)
    const { value, min, max } = a;
    const isPlain = typeof value === 'number' || typeof value === 'boolean';
    const range = min !== undefined || max !== undefined ? ` ${min ?? ''} to ${max ?? ''}` : '';
    const all = (a.options?.length ?? 0) > FewChoices ? `: ${choices(a.options!.map((o) => o.value))}` : '';
    // (a form's note on a value of any kind says to look elsewhere: this is there)
    const note =
      own(values, `${c.id}.${a.name}`) ??
      (a.kind === 'value' ? own(values, a.name) : FormNote.test(a.note ?? '') ? '' : a.note);
    const about = [a.description ?? a.label, note, isPlain ? `default ${value}` : '', a.required ? 'required' : ''];
    return `${argumentWords(a, undefined, () => `one of ${a.options!.length}`)}${range}${all}: ${oneLine(about.filter(Boolean).join('; '), 300)}`;
  };
  /** (never a line with a gap in it: whoever copies it gets a syntax error) */
  const runLines = () => {
    if (!run) return [];
    const how = runs?.(c) ?? (neededBy(c).length ? undefined : {});
    if (!how) return [];
    return 'first' in how ? [`First: ${how.first}`] : [`Run: ${runLine(run, c.id, how.args)}`];
  };
  return {
    name: nameInWords(c.id, 80),
    ...(args.length ? { takes: `{ ${args.map((a) => argumentWords(a, undefined, someOf)).join(', ')} }` } : {}),
    words: own(foundBy, c.id),
    about: oneLine([c.title, c.description].filter(Boolean).join('. '), 200),
    // (told of the one that is asked for)
    get more() {
      return moreOf();
    },
  };
  function moreOf(): string[] {
    return [
      ...runLines(),
      ...(c.reason ? [`Not now: ${oneLine(clean(c.reason), 200)}`] : []),
      ...args.map(each),
      ...unique(args.map((a) => a.format ?? '')).flatMap((format) => notes[format] ?? []),
      ...(c.unloaded ? ['What it takes is known once its part is loaded'] : []),
    ];
  }
}

/** The commands, by the first word of their ids. */
export function commandAreas(catalogue: readonly CommandInfo[], words: CommandWords = {}): Area[] {
  const ids = new Set(catalogue.map((c) => c.id));
  const told = catalogue.filter((c) => !isOneOf(c.id, ids)).sort((a, b) => a.id.localeCompare(b.id));
  const areas = new Map<string, AreaEntry[]>();
  for (const c of told) {
    const area = c.id.split('.')[0];
    const entries = areas.get(area) ?? [];
    areas.set(area, entries);
    entries.push(commandEntry(c, words));
  }
  return [...areas].map(([name, entries]) => ({ name, about: 'commands', entries }));
}
