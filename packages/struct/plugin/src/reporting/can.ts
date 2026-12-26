/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What there is (plugin › Reporting › Describing): `describe({ can })`, from this plugin's own catalogue and registries.
// `molstar`'s reference is written with the same functions (`scripts/view-reference.mjs`), so neither says what the
// other does not. A chunk of its own, fetched when it is asked.

import { type Area, type AreaEntry, allInWords, askedInWords, type Synonyms } from '@molstar/core/util/areas-in-words';
import { inCode, nameInWords, oneLine, quoted } from '@molstar/core/util/line-of-words';
import { commandAreas, type CommandInfo, runLine } from '@molstar/core/util/commands-in-words';
import { DefaultStructPluginConfig } from '../config.js';
import { LazyRepresentations } from '../features/look/lazy.js';
import { EngineColorThemeNames } from '../features/look/choices.js';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';
import { BuiltInRows, ExtensionRows, missingCommand, missingFormat, missingTheme } from './brought-by.js';
import { FormatWords, FoundBy, PyMOLWords, ValueWords } from './examples.js';
import { importWords } from './import-words.js';
import { chainAlone, elementAsked, onPolymer, runsNow } from './runs.js';
import { redactText } from '../security/text.js';

export type { Area, AreaEntry };

const unique = <T>(list: Iterable<T>) => [...new Set(list)];

/** PyMOL's words a place is said with, by what they are of. */
export async function pymolWords(): Promise<Readonly<Record<string, readonly AreaEntry[]>>> {
  const [{ properties }, { operators }, { keywords }] = await Promise.all([
    import('@molstar/struct-query-language/transpilers/pymol/properties'),
    import('@molstar/struct-query-language/transpilers/pymol/operators'),
    import('@molstar/struct-query-language/transpilers/pymol/keywords'),
  ]);
  type Word = { readonly abbr?: readonly string[]; readonly '@desc'?: string; readonly isUnsupported?: boolean };
  const entry = ([name, w]: readonly [string, Word]): AreaEntry => ({
    name: unique([name, ...(w.abbr ?? [])]).join(', '),
    ...(w['@desc'] ? { about: oneLine(w['@desc'].trim(), 300).replace(/\s+/g, ' ') } : {}),
  });
  const read = ([, w]: readonly [string, Word]) => !w.isUnsupported;
  return {
    'What an atom has': (Object.entries(properties) as [string, Word][]).filter(read).map(entry),
    'Between them': (operators as unknown as (Word & { name: string })[])
      .map((o) => [o.name, o] as const)
      .filter(read)
      .map(entry),
    'By name': Object.entries(keywords)
      .filter(([, w]) => !!w.map)
      .map(([name, w]) => entry([name, w as Word])),
  };
}

const engineOf = (plugin: StructPlugin) => (plugin as StructPluginInternals).host.engine.representation.structure;

/** The color themes a command or a part takes by name. */
export const colorThemesOf = (plugin: StructPlugin): string[] =>
  unique([
    ...engineOf(plugin).themes.colorThemeRegistry.types.map(([name]) => name),
    // (those that load on first use, an extension's too)
    ...(plugin.models.themes?.catalog.value ?? []).map((t) => t.name),
    ...Object.keys(EngineColorThemeNames),
  ]);

export const representationsOf = (plugin: StructPlugin): string[] =>
  unique([...engineOf(plugin).registry.types.map(([name]) => name), ...Object.keys(LazyRepresentations)]);

const isGroup = (v: unknown): v is Readonly<Record<string, unknown>> =>
  typeof v === 'object' && v !== null && !Array.isArray(v) && Object.keys(v).length > 0;

/** A default in words: what it is, or of what it is made. */
function defaultWords(v: unknown): string {
  if (typeof v === 'function') return 'a function';
  if (v === undefined) return 'none';
  const text = JSON.stringify(v);
  if (text.length <= 80 && !/https?:/.test(text)) return text;
  return isGroup(v) ? `{ ${oneLine(Object.keys(v).join(', '), 200)} }` : `a ${Array.isArray(v) ? 'list' : 'text'}`;
}

/** What a plugin is made with (`config`), each with its default: never what this one was given, which is its host's. */
export function settings(): AreaEntry[] {
  return Object.entries(DefaultStructPluginConfig()).flatMap(([area, items]) =>
    Object.entries(items as object).map(([item, value]) => ({
      name: `${area}.${item}`,
      about: `default ${defaultWords(value)}`,
    })),
  );
}

/** What the plugin does on its own, changed while it runs. */
export const behaviorsOf = (plugin: StructPlugin): AreaEntry[] =>
  plugin.behaviors.list().map((b) => ({
    name: nameInWords(b.id, 80),
    about: oneLine(`${b.description ?? b.label}${b.enabled ? '' : ' (off)'}`, 200),
    ...(Object.keys(b.params).length ? { takes: `{ ${Object.keys(b.params).join(', ')} }` } : {}),
  }));

/** The features and extensions this composition has not, or not all of, with what each brings. */
function notHere(catalogue: readonly CommandInfo[], formats: readonly string[]): AreaEntry[] {
  const ids = catalogue.map((c) => c.id);
  const has = (command: string) =>
    command.endsWith('*') ? ids.some((id) => id.startsWith(command.slice(0, -1))) : ids.includes(command);
  return [...BuiltInRows, ...ExtensionRows].flatMap(({ name, from, commands, formats: reads, themes }) => {
    const brings = [...(commands?.split(' ') ?? []), ...(reads?.split(' ') ?? [])];
    const missing = brings.filter((b) => !has(b) && !formats.includes(b));
    // (an extension of themes alone: whether it is here, its themes say)
    if (!name || !missing.length) return [];
    const [what, list] = from ? ['an extension', 'extensions'] : ['a feature', 'features'];
    const line = `${importWords(name, from ?? '@molstar/struct-plugin/default')}, then ${list}: [${name}] as it is made`;
    const isPart = missing.length < brings.length;
    return [
      {
        name,
        about: `${what}${isPart ? `, here without ${missing.slice(0, 4).join(', ')}${missing.length > 4 ? ` and ${missing.length - 4} more` : ''}` : ''}: ${line}`,
        more: [`Brings ${[...(isPart ? missing : brings), ...(themes?.split(' ') ?? [])].join(', ')}`],
      },
    ];
  });
}

/** Another word for one that is looked for. */
const Wishes: Synonyms = {
  colour: ['color'],
  sele: ['selection'],
  opacity: ['transparency'],
  transparent: ['transparency'],
  align: ['superpose'],
  map: ['density'],
  isolevel: ['isovalue'],
  movie: ['animation'],
  story: ['snapshot'],
};

/** The commands' areas that only extensions bring: the first told shorter. */
const ofExtensions = () => {
  const areas = (rows: typeof BuiltInRows) =>
    rows.flatMap((r) => (r.commands?.split(' ') ?? []).map((c) => c.split('.')[0]));
  const own = new Set([...areas(BuiltInRows), 'data', 'structure', 'representation', 'component', 'camera', 'canvas']);
  return new Set(areas(ExtensionRows).filter((a) => !own.has(a)));
};

/** Everything this plugin has, by area; `by`: the plugin as who asks writes it. */
export async function areasOf(plugin: StructPlugin, by = 'plugin', asked = ''): Promise<Area[]> {
  const catalogue = plugin.commands.catalogue();
  const { targets, models } = plugin;
  const languages = targets.languages.map((l) => l.id);
  const formats = (models.formats?.value ?? []).map((f) => f.id);
  const words = languages.includes('pymol') ? Object.values(await pymolWords()).flat() : [];
  const isAdded = new Set(targets.words.map(({ word }) => word.name.toLowerCase()));
  // (an added word is among the keywords too: it is told once, as what was added)
  const keywords = targets.keywords.filter((k) => !isAdded.has(k.name.toLowerCase()));
  const own = keywords.map((k) => ({ name: oneLine(k.name, 80), about: oneLine(k.description, 200) }));
  const added = targets.words.map(({ word }) => ({
    name: nameInWords(word.name, 80),
    // (whoever added it wrote this)
    ...(word.about ? { about: `added here: ${quoted(oneLine(word.about, 200))}` } : {}),
  }));
  const others = languages.filter((l) => l !== targets.defaultLanguage);
  const run = `${by}.commands.run`;
  const has = new Set(catalogue.map((c) => c.id));
  /** Names, each with the command that takes it: whole, or where it goes in one. */
  const names = (
    list: readonly string[],
    id: string,
    arg: string,
    args?: (code: string, name: string) => string | undefined,
  ) =>
    list.map((n): AreaEntry => {
      const name = nameInWords(n, 80);
      const words = Object.hasOwn(FoundBy, n) ? FoundBy[n] : undefined;
      if (!has.has(id)) return { name, words };
      return {
        name,
        words,
        get more() {
          const whole = args?.(inCode(n), n);
          return [whole ? `Run: ${runLine(run, id, whole)}` : `Given to ${id}: { ${arg}: ${inCode(n)} }`];
        },
      };
    });
  /** On what is loaded; none: nothing is, or nothing that it applies to. */
  const shown = (arg: string, code: string, applies?: (structure: string) => boolean) => {
    const target = onPolymer(plugin, applies);
    return target && `{ target: ${target}, ${arg}: ${code} }`;
  };
  const takenBy = (id: string) => (has.has(id) ? `; ${id} takes one` : '');
  const extensions = ofExtensions();
  return [
    {
      name: 'places',
      about: `words of a place, a target: 'ligand', 'A:45-60', { chain: 'A', residue: 45 }${words.length ? ", 'chain A and resi 45-60'" : ''}${others.length ? `; ${others.join(', ')} by its name first, '${others[0]}: …'` : ''}`,
      entries: [
        ...elementAsked(plugin, asked, run),
        ...added,
        ...own,
        ...words.filter((w) => !own.some((o) => o.name === w.name)),
      ],
      isBrief: true,
    },
    {
      name: 'representations',
      about: `how a thing is shown${takenBy('representation.set')}`,
      entries: names(representationsOf(plugin), 'representation.set', 'type', (n) => shown('type', n)),
      isBrief: true,
    },
    {
      name: 'color themes',
      about: `colors by a property${takenBy('representation.color-by')}`,
      entries: names(colorThemesOf(plugin), 'representation.color-by', 'theme', (n, name) =>
        shown('theme', n, (s) => models.themes?.appliesNow([s], name) !== 'none'),
      ),
      isBrief: true,
    },
    {
      name: 'formats',
      about: `files it reads${takenBy('data.load-url')}`,
      entries: names(formats, 'data.load-url', 'format'),
      isBrief: true,
    },
    {
      name: 'sources',
      about: `archives, by an id${takenBy('data.load-entry')}`,
      entries: Object.entries(plugin.config.data.entries).flatMap(([source, { id }]) =>
        names([source], 'data.load-entry', 'source', (n) =>
          // (a host's own example is a text of the host)
          /^[\w.-]{1,40}(,[\w.-]{1,40})*$/.test(id?.example ?? '')
            ? `{ source: ${n}, ids: '${id!.example}' }`
            : undefined,
        ),
      ),
      isBrief: true,
    },
    ...commandAreas(catalogue, {
      clean: redactText,
      notes: { ...FormatWords, target: `${FormatWords.target}${words.length ? PyMOLWords : ''}` },
      values: { ...ValueWords, 'representation.hide.target': chainAlone(plugin, run) },
      foundBy: FoundBy,
      runs: runsNow(plugin, run),
      run,
    }).map((a) => (extensions.has(a.name) ? { ...a, yields: true } : a)),
    {
      name: 'behaviors',
      about: `what it does on its own: ${by}.behaviors.update(id, params)`,
      entries: behaviorsOf(plugin),
      isBrief: true,
    },
    {
      // (`settings` are the commands of what a person sets)
      name: 'config',
      about: 'settings given as it is made: config: { history: { limit: 5 } }',
      entries: settings(),
      isBrief: true,
      yields: true,
    },
    {
      name: 'not here',
      about: 'to be added as it is made',
      entries: notHere(catalogue, formats),
      isBrief: true,
      yields: true,
    },
  ].filter((a) => a.entries.length);
}

/** Who asks: how it writes the plugin, and what it has beside it (the parts of a mount), told first. */
export interface AskedBy {
  readonly plugin?: string;
  readonly more?: readonly Area[];
}

export async function whatThereIs(
  plugin: StructPlugin | undefined,
  asked: true | string,
  head: string,
  { plugin: by = 'plugin', more = [] }: AskedBy = {},
): Promise<string> {
  // (a part that loads on first use says what it takes once it is there)
  if (plugin && asked !== true && plugin.commands.get(asked)?.load) await plugin.commands.load(asked);
  const areas = [...more, ...(plugin ? await areasOf(plugin, by, asked === true ? '' : asked) : [])];
  if (asked !== true)
    return askedInWords(asked, areas, {
      synonyms: Wishes,
      // (of a plugin that is not made yet nobody knows what it will have)
      ...(plugin
        ? { elsewhere: (name) => missingCommand(name, () => false) ?? missingFormat(name) ?? missingTheme(name) }
        : {}),
    });
  const first = areas.find((a) => a.name === 'representation') ?? areas[0];
  return allInWords(
    [
      head,
      `One area, command or word: describe({ can: '${first?.name}' })`,
      ...(plugin
        ? [
            `A command: ${runLine(`${by}.commands.run`, 'id', 'args')} answers { ok, message, value } and never throws`,
            "A structure is named by '1CBS', '#1' or its ref, wherever a command takes one",
          ]
        : []),
    ].join('\n'),
    areas,
  );
}
