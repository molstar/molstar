/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a text may be cut (styles §10, Cut text): after a whole word, a first word inside it. The browser finds the
// place, in the layout it does anyway: nothing is measured, for one line or a hundred thousand rows.

/** A soft hyphen: a line may end here, and only a line that does draws the mark (`hyphenate-character: "…"`). */
const Cut = '\u00ad';
/** A word joiner: a line never ends here. */
const Join = '\u2060';
/** Draws nothing and reads as a letter to the line breaker: before a comma, where a line would never end by itself. */
const Letter = '\u2061';
/** A space no line ends at. */
const Space = '\u00a0';

/** Scripts written without spaces: their words are found by a dictionary. */
const Unspaced =
  /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}\p{Script=Thai}\p{Script=Lao}\p{Script=Khmer}\p{Script=Myanmar}]/u;
/** Letters a line may end beside by itself (no space, no hyphen): a word with one is joined at every place. */
const Breaking =
  /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}\p{Script=Hangul}\p{Script=Bopomofo}\p{Script=Yi}\p{Script=Thai}\p{Script=Lao}\p{Script=Khmer}\p{Script=Myanmar}\u3000-\u30ff\uff00-\uffef]/u;
/** What a cut leaves out with the words after it: a comma, a dash, a separating dot. */
const Trailing = /[,;:.·•|/\\–—_\-([{]+$/u;
/** No code unit of these joins another into one character. */
const Single = /^[\x21-\u02ff\u2010-\u2027\u202f]*$/;
const Ascii = /^[\x21-\x7e]*$/;
const AsciiMark = /[^A-Za-z0-9]/g;
const Word = /^[\p{L}\p{M}\p{N}]/u;

const hasSegmenter = typeof Intl !== 'undefined' && 'Segmenter' in Intl;
const characters = hasSegmenter ? new Intl.Segmenter() : undefined;
let words: Intl.Segmenter | undefined;

/** A text's characters as a person sees them: a letter with its marks one, an emoji of several parts one. */
export function charactersOf(text: string): string[] {
  if (Single.test(text) || !characters) return [...text];
  const out: string[] = [];
  for (const s of characters.segment(text)) out.push(s.segment);
  return out;
}

/** A word that may be cut between two of its characters, not after a dot or a dash in it. */
function inside(word: string): string {
  let out = '';
  for (const c of charactersOf(word)) out += c + (Trailing.test(c) ? Join : Cut);
  return out;
}

/** A word that is never cut: joined where the browser would let a line end (a hyphen, a slash, an emoji, letters
 * without spaces between words). `word-break: keep-all` would join those too, but WebKit then breaks at no soft hyphen. */
function whole(word: string): string {
  if (Ascii.test(word)) return word.replace(AsciiMark, `$&${Join}`);
  let out = '';
  // (none before its first letter: a joiner after a word's cut would take that cut away)
  if (Breaking.test(word)) for (const c of charactersOf(word)) out += c + Join;
  else for (const c of charactersOf(word)) out += Word.test(c) ? c : `${Join}${c}${Join}`;
  return out;
}

/** The words of a run without spaces, each with the marks after it. */
export function wordsIn(run: string): string[] {
  if (!hasSegmenter || !Unspaced.test(run)) return [run];
  words ??= new Intl.Segmenter(undefined, { granularity: 'word' });
  const out: string[] = [];
  for (const { segment, isWordLike } of words.segment(run)) {
    if (isWordLike || !out.length) out.push(segment);
    else out[out.length - 1] += segment;
  }
  return out;
}

/**
 * `text` as a line that may only end where a cut may be (styles §10): after a whole word, before the comma or dash that
 * follows it, and inside the first word, between two characters. Drawn in a box one line high that wraps
 * (`components/cut-text`'s styles), it shows the most that fits, then "…". A no-break space in `text` keeps its two
 * words together ("12 Å"). `trails`: the first word is not cut inside (what does not fit is dropped whole).
 */
export function cutWords(text: string, trails = false): string {
  let out = '';
  // a word came: a separator before the first is none
  let begun = false;
  for (const run of text.split(/[^\S\u00a0\u202f]+/u)) {
    if (!run) continue;
    if (out) out += Space;
    for (const word of wordsIn(run)) {
      const end = word.length - (Trailing.exec(word)?.[0].length ?? 0);
      // separators alone: no word to cut after
      if (!end) {
        out += whole(word);
        continue;
      }
      const name = word.slice(0, end);
      out += !begun && !trails ? inside(name) : whole(name) + Cut;
      begun = true;
      if (end < word.length) out += Letter + Join + whole(word.slice(end));
    }
  }
  return out.endsWith(Cut) ? out.slice(0, -1) : out;
}
