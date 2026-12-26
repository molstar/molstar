/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Property } from '../types.js';
import { keywords } from './keywords.js';
import { properties } from './properties.js';
import { _all as all } from './symbols.js';
import { type LanguageWords, isCompared, nearestWord, UnknownWordError } from '../words.js';

// What a selection that cannot be read says: what is missing, and what to write in its place.

/** The parser's: a value or a property that stands alone. `explain` says which. */
export const NotCompared = 'expected a comparison';

const example = "a selection reads like 'ALA and chain = A'";

const Names: ReadonlyMap<string, Property> = new Map(
  Object.entries(properties).flatMap(([name, p]) =>
    [name, ...(p.abbr ?? [])].map((n): [string, Property] => [n.toLowerCase(), p]),
  ),
);
const Words = [
  ...[...Names].filter(([, p]) => !p.isUnsupported).map(([name]) => name),
  ...Object.keys(keywords).filter((k) => keywords[k].map),
];

/** Jmol's words that are read here. */
export const OwnWords: ReadonlySet<string> = new Set(
  [...all.Properties, ...all.Operators, ...all.Keywords, 'within'].map((w) => w.toLowerCase()),
);

/** A property that is not compared, or compared with nothing. */
function property(text: string, reads: (text: string) => boolean): string | undefined {
  for (const m of text.matchAll(/(?<![\w"'.:%^[]|[=<>]\s*)[a-z]\w*(?!\w)/gi)) {
    const [name] = m;
    const p = Names.get(name.toLowerCase());
    if (!p) continue;
    const rest = text.slice(m.index + name.length).trimStart();
    const op = /^(?:LIKE(?!\w)|[<>!=]=?)/i.exec(rest)?.[0];
    const next = /^(?!(?:and|or|not)(?!\w))("[^"]*"|'[^']*'|[\w*?.-]+)/i.exec(
      op ? rest.slice(op.length).trimStart() : rest,
    );
    if (op && next) continue;
    // a word of its own as well (`helix`)
    if (!op && !next && reads(name)) continue;
    if (p.isUnsupported) return `'${name}' is not supported`;
    const write = next && `${name} = ${next[1]}`;
    if (write && reads(write)) return `'${name}' is compared with its value: write ${write}`;
    return `'${name}' needs ${op ? `a value after '${op}'` : 'a comparison'}: write ${p['@examples'][0]}`;
  }
  return undefined;
}

/** A word that joins or negates, without what it needs. */
function operand(text: string): string | undefined {
  const start = /^[\s(]*(and|or)(?!\w)/i.exec(text)?.[1];
  if (start) return `'${start}' needs a selection before it: write ALA ${start} GLY`;
  const end = /(?:^|[\s(!&|,])(and|or|not|[!&|,])\s*(?:$|\)|(?:and|or)(?!\w))/i.exec(text)?.[1];
  if (!end) return undefined;
  return `'${end}' needs a selection after it: write ${/^(not|!)$/i.test(end) ? '' : 'ALA '}${end} GLY`;
}

/** The parser's error as what to write; its `line L column C` (what callers read the offset from) kept. */
export function explain(
  text: string,
  error: unknown,
  reads: (text: string) => boolean,
  words?: LanguageWords,
): unknown {
  if (!(error instanceof Error) || !/^expected/.test(error.message)) return error;
  const at = /line (\d+) column (\d+)/.exec(error.message);
  const line = (at && text.split('\n')[+at[1] - 1]) ?? '';
  const [before, rest] = at ? [line.slice(0, +at[2] - 1), line.slice(+at[2] - 1)] : ['', ''];
  const bare = text.replace(/"[^"]*"|'[^']*'/g, '""');
  const [open, closed] = [bare.split('(').length, bare.split(')').length];
  const said =
    (/within(?!\w)/i.test(bare) && !/within\s*\(\s*[\d.]+\s*,\s*[^\s)]/i.test(bare)
      ? "'within' takes a distance and a selection: write within(5, [HEM])"
      : undefined) ??
    property(text, reads) ??
    operand(bare) ??
    (open > closed ? "a ')' is missing at its end" : closed > open ? "there is a ')' without its '('" : undefined) ??
    value(bare, words) ??
    unknown(text, words) ??
    (/^[\w[:"']/.test(rest) && /[\s)\]]$/.test(before)
      ? "join conditions with 'and' or 'or': write ALA or GLY"
      : example);
  const none = typeof said === 'string' ? undefined : said;
  const message = none?.message ?? (said as string);
  const placed = at ? `cannot read the selection at ${at[0]}: ${message}` : message;
  return none ? new UnknownWordError(placed, none.word, none.compared) : new Error(placed);
}

/** An added word with a value: Jmol's text compares its own properties alone. */
function value(text: string, words: LanguageWords | undefined): string | undefined {
  for (const [whole, name] of text.matchAll(/(?<![\w.])([a-z]\w*)\s*(?:[<>!]=?|==?)\s*[\w.+-]+/gi)) {
    if (words?.get(name)?.compare)
      return `'${name}' has values, which Jmol's text does not compare: write pymol: ${whole}`;
  }
  return undefined;
}

/** A word that is none of Jmol's, nor the name of a residue. */
function unknown(text: string, words: LanguageWords | undefined): UnknownWordError | string | undefined {
  const quoted = /^\s*(["'])(.*)\1\s*$/.exec(text);
  if (quoted) return `text in quotes is compared: write chain = "${quoted[2] || 'A'}"`;
  for (const [word] of text.matchAll(/(?<![\w"'.:%^[*]|[=<>]\s*)[a-z]\w{4,}(?!\w)/gi)) {
    const lower = word.toLowerCase();
    if (Names.has(lower) || Object.hasOwn(keywords, lower)) continue;
    if (lower === 'water') return "'water' is not read here: write HOH";
    const near = nearestWord(lower, Words, words);
    const message = `'${word}' is not a word of Jmol${near ? `. Did you mean '${near}'?` : `: ${example}`}`;
    return new UnknownWordError(message, word, isCompared(text, word));
  }
  return undefined;
}
