/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Diagnostic, error, type Span } from '../diagnostics.js';
import type { Unit } from '../dialect.js';

// ChimeraX's lines (_spec §3.4): a new line or `;` ends a command, `#` is a comment only where a command starts, `~`
// before a name takes it back. A specification is the longest beginning that has the shape of one; whether it reads is
// its language's to say.

export interface ChimeraXUnit extends Unit {
  /** `~show`. */
  readonly off: boolean;
  /** The command as typed, without the `~`, and its place. */
  readonly word: string;
  readonly wordAt: Span;
  /** What follows it, and where that starts. */
  readonly rest: string;
  readonly restAt: number;
}

export function splitChimeraX(text: string): {
  readonly units: readonly ChimeraXUnit[];
  readonly diagnostics: readonly Diagnostic[];
} {
  const units: ChimeraXUnit[] = [];
  const diagnostics: Diagnostic[] = [];
  let at = 0;
  while (at < text.length) {
    at += /^[\s;]*/.exec(text.slice(at))![0].length;
    if (at >= text.length) break;
    if (text[at] === '#') {
      const end = text.indexOf('\n', at);
      at = end < 0 ? text.length : end + 1;
      continue;
    }
    let to = at;
    let quote = -1;
    for (; to < text.length; to++) {
      const c = text[to];
      if (c === '\n') break;
      if (quote >= 0) {
        if (c === text[quote]) quote = -1;
      } else if (c === ';') break;
      // `@O5'` is an atom's name
      else if ((c === '"' || c === "'") && /[\s=]/.test(text[to - 1] ?? ' ')) quote = to;
    }
    if (quote >= 0) diagnostics.push(error('syntax', 'A quote is not closed.', { from: quote, to }));
    const line = text.slice(at, to);
    const [head, tilde, word] = /^(~?\s*)([^\s~]*)/.exec(line)!;
    const from = at + tilde.length;
    units.push({
      name: `${tilde ? '~' : ''}${word}`,
      off: !!tilde,
      word,
      wordAt: { from, to: from + word.length },
      rest: line.slice(head.length),
      restAt: at + head.length,
      at: { from: at, to: at + line.trimEnd().length },
      source: line.trimEnd(),
    });
    at = to + 1;
  }
  return { units, diagnostics };
}

/** `#800080`, `#80008080`; of three or four digits only with a letter: `#123` is a model. */
export const HexColor = /#(?:[\da-f]{8}|[\da-f]{6}|(?=\d*[a-f])[\da-f]{3,4})(?=\s|$)/iy;

/** A color cut to three or four digits, all numbers: ChimeraX reads a model. */
export const ShortHexDigits = /#\d{3,4}(?=\s|$)/y;

/** Where a comment begins on a command's own line, which ChimeraX reads as a model: `# note`, `#note`. */
export function noteAt(text: string): number | undefined {
  let quote = '';
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (quote) quote = c === quote ? '' : quote;
    else if ((c === '"' || c === "'") && /[\s=]/.test(text[i - 1] ?? ' ')) quote = c;
    else if (c === '#' && /\s/.test(text[i - 1] ?? ' ') && /^#(?:\s|$|[a-z])/i.test(text.slice(i))) {
      HexColor.lastIndex = i;
      if (!HexColor.test(text)) return i;
    }
  }
  return undefined;
}

const Tilde = /\s*~/y;
const Value = `(?:\\[[^\\]]*\\]|,\\s*|[^\\s&|()#/:@,~=<>!"[\\]])*`;
const Test = `\\s*(?:!==|==|!=|>=|<=|[=<>])\\s*(?:"[^"]*"|'[^']*'|${Value})`;
const Level = new RegExp(`\\s*(?:([#/:@])\\1\\^?${Value}(?:${Test})?|[#/:@](?![<>])!?${Value})`, 'y');
const Word = new RegExp(
  `\\s*[A-Za-z0-9_]+(?:-[A-Za-z0-9_]+)*(?:[+-](?![A-Za-z0-9_]))?(?:[#/:@](?![<>])${Value})*`,
  'y',
);
const Zone = /\s*[#/:@][<>]\s*[\d.]*/y;
const Join = /\s*[&|]/y;

const after = (re: RegExp, text: string, at: number) => {
  re.lastIndex = at;
  return re.test(text) ? re.lastIndex : undefined;
};

/** Where the specification that starts at `from` ends: `from` where none does. */
export function specEnd(text: string, from: number, colors = false): number {
  let at = from;
  for (;;) {
    for (let t = after(Tilde, text, at); t !== undefined; t = after(Tilde, text, at)) at = t;
    const start = at + /^\s*/.exec(text.slice(at))![0].length;
    if (text[start] === '(') {
      const inner = specEnd(text, start + 1);
      const close = after(/\s*\)/y, text, inner);
      if (close === undefined) return inner;
      at = close;
    } else if (/[#/:@]/.test(text[start] ?? '')) {
      for (;;) {
        const next = at + /^\s*/.exec(text.slice(at))![0].length;
        if (colors && after(HexColor, text, next) !== undefined) break;
        // `#1 #888`: two models never follow one another
        if (colors && next > start && after(ShortHexDigits, text, next) !== undefined) break;
        const end = after(Level, text, at);
        if (end === undefined) break;
        at = end;
      }
      if (at < start) return at;
    } else at = after(Word, text, at) ?? at;
    for (let z = after(Zone, text, at); z !== undefined; z = after(Zone, text, at)) at = z;
    const joined = after(Join, text, at);
    if (joined === undefined) return at;
    at = joined;
  }
}
