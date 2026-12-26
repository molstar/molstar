/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { splitGraphemes } from './text-measure.js';

// A text from data (a file's, a server's, a visitor's) inside a line of words: `describe()`, a message
// (_spec/README.md, Lines of words). Plain text only: nothing here builds markup.

/**
 * C0 controls but tab and newline, DEL and the C1 controls, the bidi embeddings and overrides (U+202A–U+202E) and the
 * isolates (U+2066–U+2069): what lets a label reorder or hide what is shown around it.
 */
const Controls = /[\u0000-\u0008\u000b-\u001f\u007f-\u009f‪-‮⁦-⁩]/g;

/** `text` without its control characters and bidi overrides (tab and newline kept). */
export function stripControls(text: string): string {
  Controls.lastIndex = 0;
  return Controls.test(text) ? text.replace(Controls, '') : text;
}

/** What ends a line, in any text (a tab too, and the blank Braille cell: a space no pattern knows), with the space after it. */
const Breaks = /[\t-\r\u0085\u2028\u2029\u2800]\s*/g;
/**
 * What is there and not seen: soft hyphens, fillers, zero widths, direction marks, tags and variations.
 */
const Unseen =
  /[\u00ad\u034f\u061c\u115f\u1160\u180e\u200b\u200e\u200f\u2060-\u2064\u206a-\u206f\u3164\ufeff\uffa0\u{e0000}-\u{e0fff}]/gu;
/**
 * A joiner stays between two letters of a script that is written with them (Arabic's, Sinhala's: without it the word is
 * another), and one of width between two pictures; anywhere else it is unseen.
 */
const Joiners =
  /(?<![\u0600-\u0dff\u1000-\u109f\u1780-\u18af])[\u200c\u200d](?<!\p{Extended_Pictographic}[\ufe0f\u{1f3fb}-\u{1f3ff}]?\u200d)|[\u200c\u200d](?![\u0600-\u0dff\u1000-\u109f\u1780-\u18af]|(?<=\u200d)\p{Extended_Pictographic})/gu;
/** Half a character of two code units. */
const Halves = /\p{Surrogate}/gu;
/** The longest one character is of (an emoji of a family has 11 code units); marks without end are none. */
const MaxCharacter = 24;

/**
 * A text from data inside a line of words (a message, `describe()`): one line, nothing in it unseen, at most `max`
 * whole characters, a longer one cut with `…`. Why beside `plainText`: a label's own line breaks are its look; in a
 * line of words one would make a line that reads as the program's.
 */
export function oneLine(text: string, max = 256): string {
  // (what is cut away need not be cleaned)
  const s = stripControls(text.slice(0, max * MaxCharacter).replace(Breaks, ' '))
    .replace(Unseen, '')
    .replace(Joiners, '')
    .replace(Halves, '\ufffd');
  if (s.length <= max && text.length <= max * MaxCharacter) return s;
  const characters = splitGraphemes(s);
  const whole = characters.findIndex((c) => c.length > MaxCharacter);
  if (characters.length <= max && whole < 0 && text.length <= max * MaxCharacter) return s;
  const end = Math.min(characters.length, max - 1, whole < 0 ? max : whole);
  return `${characters.slice(0, end).join('')}…`;
}

/**
 * A name from data (a chain's, a residue's, an entry's) in a line of words: one word as it is; more of them, one that is
 * no word (`(hidden)`) and one of the program's own (`none`) quoted.
 */
export function nameInWords(name: string, max = 40): string {
  if (!name || (name.length <= 8 && PlainWord.test(name) && !OwnWord.test(name))) return name;
  const s = oneLine(name, max).replace(/\s+/g, ' ').trim();
  return Word.test(s) && !OwnWord.test(s) ? s : quoted(s);
}
const PlainWord = /^\w[\w'*+.-]*$/;
const Word = /^[\p{L}\p{N}_][\p{L}\p{N}\p{M}\u200c\u200d_'"*+./\u2032\u2033-]*…?$/u;
/** What a line of words says of itself, where a name could stand. */
const OwnWord = /^(none|nothing|here|there|hidden|failed|pending|problem|hint|selected)$/i;

/** A text as code writes it, in single quotes and on one line whatever is in it: what is copied into a run is that text. */
export const inCode = (text: string): string =>
  `'${text
    .replace(/[\\']/g, '\\$&')
    .replace(/[^\p{L}\p{M}\p{N}\p{P}\p{S} ]/gu, (c) => `\\u{${c.codePointAt(0)!.toString(16)}}`)}'`;

/** A line of words in quotes; its own quotes are single ones, so that it ends where it ends. */
export const quoted = (line: string): string => `"${line.replaceAll('"', "'")}"`;
