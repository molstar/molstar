/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { oneLine, quoted } from './line-of-words.js';
import { nearest } from './nearest.js';

// What a program has, told as text to who asks it (`describe({ can })`; _spec/README.md, Areas in words): all of it, an
// area, or one thing. The texts are given clean (`line-of-words.ts`); here they are only put together and kept short.

/** One thing there is: a command, a word, a setting. */
export interface AreaEntry {
  readonly name: string;
  /** What it takes, right after its name. */
  readonly takes?: string;
  readonly about?: string;
  /** Other words people have for it: it is found by them, and they are not told. */
  readonly words?: readonly string[];
  /** Lines said only when it is asked for by its name. */
  readonly more?: readonly string[];
}

export interface Area {
  readonly name: string;
  /** What these are and how one is used, a sentence. */
  readonly about: string;
  readonly entries: readonly AreaEntry[];
  /** In the whole, its names alone; found by a word, after the others. */
  readonly isBrief?: boolean;
  /** Where all of it is too long, this is told shorter before any that does not yield. */
  readonly yields?: boolean;
}

/** What else is looked for with a word, by it: another word, or a thing's whole name. `{ colour: ['color'] }`. */
export type Synonyms = Readonly<Record<string, readonly string[]>>;

/** The longest answers, in letters: of everything, of what was asked for. */
export const AreaLimits = { all: 16_000, one: 4_000 } as const;

const lineOf = (e: AreaEntry, takes = true) =>
  `${e.name}${takes && e.takes ? ` ${e.takes}` : ''}${e.about ? `: ${e.about}` : ''}`;
const lengthOf = (lines: readonly string[]) => lines.reduce((n, l) => n + l.length + 1, 0);

/** Lines whole, as many as fit; what is left is counted. */
function fitted(lines: readonly string[], room: number): string[] {
  if (lengthOf(lines) <= room) return [...lines];
  const kept: string[] = [];
  let left = room - 60;
  for (const l of lines) {
    if ((left -= l.length + 1) < 0) break;
    kept.push(l);
  }
  return [...kept, `and ${lines.length - kept.length} more: ask for one by its name`];
}

/** The names of one thing: a word and its short forms (`resi, resident`). */
const namesIn = (e: AreaEntry) => [bare(e.name), ...e.name.split(', ')].map((n) => bare(n).toLowerCase());
/** A name that is told in quotes, without them. */
const bare = (name: string) => /^"(.*)"$/.exec(name)?.[1] ?? name;

/** Names in one line, as many as fit. */
function namesOf({ name, about, entries }: Area, room = Number.POSITIVE_INFINITY): string {
  const head = `${name} (${entries.length}; ${about}): `;
  const names = entries.map((e) => e.name);
  let text = names.join(', ');
  if (head.length + text.length > room) {
    let n = names.length;
    while (n > 0 && head.length + text.length + 20 > room) text = names.slice(0, --n).join(', ');
    text += `${n ? ', ' : ''}and ${names.length - n} more`;
  }
  return head + text;
}

/**
 * Everything, a line a thing. Too long, the longest area is told by its names alone, then by the first of them: every area
 * stays, and how many things are in it.
 */
export function allInWords(head: string, areas: readonly Area[], limit: number = AreaLimits.all): string {
  const told = areas.map((a) => {
    const names = [() => namesOf(a), () => namesOf(a, 400), () => namesOf(a, 60)];
    const lines = () => [`${a.name} (${a.about})`, ...a.entries.map((e) => `  ${lineOf(e, false)}`)].join('\n');
    const [first, ...shorter] = a.isBrief ? names : [lines, ...names];
    return { text: first(), shorter, yields: !!a.yields };
  });
  const text = () => [head, ...told.map((t) => t.text)].join('\n');
  // the longest is told shorter, a step at a time, until all of it fits
  for (let over = text().length - limit; over > 0; ) {
    const long = told.filter((t) => t.shorter.length).sort((a, b) => b.text.length - a.text.length);
    const longest = long.find((t) => t.yields) ?? long[0];
    if (!longest) break;
    const before = longest.text.length;
    longest.text = longest.shorter.shift()!();
    over -= before - longest.text.length;
  }
  const all = text();
  return all.length <= limit ? all : `${all.slice(0, limit - 1)}…`;
}

/** The longest question that is read. */
const LongestQuestion = 80;
/** The most lines a word's finds are told in. */
const Finds = 15;

/** The words a wish is made with and that name nothing: they are not looked for. */
const Little = new Set(
  'a an and any are be by can do does for from get give how i in into is it its just let like make me my of on only or please so some that the them then there these this those to us want we what with you'.split(
    ' ',
  ),
);

/** What is done to a thing: they say less of a wish than what it is done to. */
const Verbs = new Set(
  'add change clear close color colour delete draw hide load open play put remove reset save see select set show start stop take toggle turn unhide update use'.split(
    ' ',
  ),
);

const wordsOf = (text: string) => text.toLowerCase().match(/[\p{L}\p{N}]+/gu) ?? [];
/** A word without the end of its plural, as what it is looked for with. */
const stem = (word: string) => (word.length > 3 ? word.replace(/(?<=[^s])s$/, '') : word);

/** What each thing has: its name's and title's words, and all others said of it. */
interface Said {
  readonly entry: AreaEntry;
  readonly area: Area;
  readonly first: readonly string[];
  readonly rest: readonly string[];
}

function saidOf(areas: readonly Area[]): Said[] {
  return areas.flatMap((area) =>
    area.entries.map((entry) => {
      const [title = '', ...about] = (entry.about ?? '').split('. ');
      const first = [...wordsOf(entry.name), ...(area.isBrief ? [] : wordsOf(title)), ...(entry.words ?? [])];
      return { entry, area, first, rest: wordsOf(`${title} ${entry.takes ?? ''} ${about.join(' ')}`) };
    }),
  );
}

/** How well a word is found in what is said: it is the name, in its name or title, in the rest, not at all. */
function found(word: readonly string[], { entry, first, rest, area }: Said): number {
  if (namesIn(entry).some((n) => word.includes(n))) return 6;
  const isIn = (all: readonly string[]) => all.some((w) => word.some((t) => w.startsWith(t)));
  const at = isIn(first) ? 2 : isIn(rest) ? 1 : 0;
  // (what is run before what is only a name)
  return at && at * 2 + (area.isBrief ? 0 : 1);
}

/**
 * The things in whose lines all the words are, the best first; `isOfName`: in their names, titles or own words alone.
 */
function having(words: readonly (readonly string[])[], said: readonly Said[], isOfName = false): string[] {
  return said
    .flatMap((s) => {
      const each = words.map((w) => found(w, s));
      return each.every((n) => n > (isOfName ? 3 : 0)) ? [{ s, n: each.reduce((a, b) => a + b, 0) }] : [];
    })
    .sort((a, b) => b.n - a.n)
    .map(({ s: { entry, area }, n }) => `  ${lineOf(entry, n < 4 * words.length)} (${area.name})`);
}

/** Of a list of finds, the first; the others are counted. */
const some = (lines: readonly string[]) =>
  lines.length > Finds ? [...lines.slice(0, Finds), `  and ${lines.length - Finds} more`] : lines;

/** What is told under one head. */
interface Found {
  readonly head: string;
  readonly lines: readonly string[];
  /** The same, shorter. */
  readonly short?: readonly string[];
}

/** What is in the words of what there is, for a question that is no name; none: nothing is. */
function searched(name: string, areas: readonly Area[], synonyms: Synonyms): Record<'together' | 'each', Found[]> {
  const said = saidOf(areas);
  const isWord = (w: string) => said.some(({ entry }) => entry.words?.includes(w));
  const asked = [...new Set(wordsOf(name.replace(/\bshow me\b/gi, ' ')))];
  // (`b-factor` is `bfactor`)
  const joined = asked.join('');
  const isOne = asked.length > 1 && (isWord(joined) || Object.hasOwn(synonyms, joined));
  const telling = isOne ? [joined] : asked.filter((w) => !Little.has(w));
  const words = (telling.length ? telling : asked).map((w) => {
    const more = Object.hasOwn(synonyms, w) ? synonyms[w] : Object.hasOwn(synonyms, stem(w)) ? synonyms[stem(w)] : [];
    return { w, as: [stem(w), ...more] };
  });
  if (!words.length) return { together: [], each: [] };
  // (a little word that a thing is found by, `only`: told by itself, never asked of the others)
  const little = isOne ? [] : asked.filter((w) => !telling.includes(w) && telling.length && isWord(w));
  const besides = little.map((w): Found => {
    const of = said.filter(({ entry }) => entry.words?.includes(w));
    return { head: `${quoted(w)} is a word for`, lines: some(having([[w]], of)) };
  });
  const isDone = ({ w }: { w: string }) => Verbs.has(w);
  // (of a verb and a thing, `remove the label`, what only speaks of both somewhere in its text is about neither)
  const isOfBoth = words.some(isDone) && !words.every(isDone);
  const together = having(
    words.map(({ as }) => as),
    said,
    isOfBoth,
  );
  const head = `Nothing is called ${quoted(oneLine(name, 80))}`;
  if (together.length)
    return { together: [...besides, { head: `${head}; it is in the words of`, lines: some(together) }], each: [] };
  // (no line has them all: each word by itself, the things first)
  const nowhere: string[] = [];
  const inTurn = isOfBoth ? [...words.filter((w) => !isDone(w)), ...words.filter(isDone)] : words;
  const each = inTurn.flatMap(({ w, as }) => {
    const lines = having([as], said);
    if (!lines.length) nowhere.push(quoted(w));
    return lines.length ? [{ head: `${quoted(w)} is in the words of`, lines: some(lines) }] : [];
  });
  return {
    together: [],
    each: each.length
      ? [
          {
            head: `${head}, nor is it all in one line${nowhere.length ? `; nothing for ${nowhere.join(', ')}` : ''}`,
            lines: [],
          },
          ...besides,
          ...each,
        ]
      : [],
  };
}

/**
 * What was asked for: an area by its name with what each thing takes, a thing by one of its names with all that is said
 * of it; else what has all the words in it; else, of one name, the nearest and `elsewhere`, what brings it; else each word.
 */
export function askedInWords(
  asked: string,
  areas: readonly Area[],
  { elsewhere, synonyms = {}, limit = AreaLimits.one }: AskOptions = {},
): string {
  const name = asked.trim().slice(0, LongestQuestion);
  const isIt = (n: string) => n.toLowerCase() === name.toLowerCase();
  const told: Found[] = [];
  for (const a of areas) {
    if (isIt(a.name))
      told.push({
        head: `${a.name} (${a.about})`,
        lines: a.entries.map((e) => `  ${lineOf(e)}`),
        short: a.entries.map((e) => `  ${lineOf(e, false)}`),
      });
    for (const e of a.entries)
      if (namesIn(e).some(isIt))
        told.push({ head: lineOf(e), lines: [`  (${a.name}: ${a.about})`, ...(e.more ?? []).map((l) => `  ${l}`)] });
  }
  // (`label`, a representation, is what people call adding one too)
  const also = areas.flatMap((area) =>
    area.entries.filter((e) => e.words?.some(isIt)).map((entry) => ({ entry, area })),
  );
  if (told.length && also.length)
    told.push({
      head: `${quoted(oneLine(name, 80))} is a word for`,
      lines: some(also.map(({ entry, area }) => `  ${lineOf(entry, false)} (${area.name})`)),
    });
  let near: string | undefined;
  let brings: string | undefined;
  if (!told.length) {
    near = nearest(
      name,
      areas.flatMap((a) => [a.name, ...a.entries.flatMap((e) => e.name.split(', '))]),
      // (`zinc` is no `ring`)
      name.length < 6 ? 1 : undefined,
    );
    const { together, each } = searched(name, areas, synonyms);
    // (of one name, `focus.sett`, `measurement.add`, the one near and what brings it; else its words by themselves)
    brings = together.length ? undefined : elsewhere?.(name);
    if (together.length) told.push(...together);
    else if (/\s/.test(name) || (near === undefined && !brings)) told.push(...each);
  }
  if (!told.length) {
    return [
      `Nothing here is called ${quoted(oneLine(name, 80))}${near === undefined ? '' : `: did you mean ${near}?`}`,
      brings,
      `There is: ${areas.map((a) => a.name).join(', ')}`,
    ]
      .filter(Boolean)
      .join('\n')
      .slice(0, limit);
  }
  const room = Math.floor(limit / told.length) - 1;
  return told
    .map(({ head, lines, short }) => {
      const first = oneLine(head, Math.max(40, room - 80));
      const left = room - first.length - 1;
      const kept = short && lengthOf(lines) > left ? short : lines;
      return [
        first,
        ...fitted(
          kept.map((l) => (l.length > 600 ? `${l.slice(0, 599)}…` : l)),
          left,
        ),
      ].join('\n');
    })
    .join('\n')
    .slice(0, limit);
}

export interface AskOptions {
  /** What brings a name that is not here. */
  readonly elsewhere?: (name: string) => string | undefined;
  readonly synonyms?: Synonyms;
  readonly limit?: number;
}
