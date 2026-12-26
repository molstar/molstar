/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The marks inside a text, found in one pass (markdown §1): the text may be anyone's and a megabyte long, and a pattern
// that looks for a mark's end from every place it could begin takes the square of that. DOM-free.

/**
 * A mark in a text, up to `end`: `text` its words (code as written), `href` where a link or an image leads. An
 * `address`: one on the web written as it is, both as written (its character references not read).
 */
export interface Mark {
  readonly kind: 'strong' | 'em' | 'code' | 'image' | 'button' | 'link' | 'address';
  readonly start: number;
  readonly end: number;
  readonly text: string;
  readonly href: string;
}

const isSpace = (c: string) => c.trim() === '';

/** The next place of a character from one on, each stretch of the text looked through once, asked a little back too. */
function finder(text: string, of: string): (from: number) => number {
  // none between `asked` and `found`
  let asked = 0;
  let found = -1;
  return (from) => {
    if (from > found) {
      const i = text.indexOf(of, from);
      found = i < 0 ? Number.POSITIVE_INFINITY : i;
      asked = from;
    } else if (from < asked) {
      const i = text.slice(from, asked).indexOf(of);
      if (i >= 0) found = from + i;
      asked = from;
    }
    return found;
  };
}

/**
 * The marks of `text` in order, none inside another (a mark's words are read again for theirs). `isLink`: they are a
 * link's words, where an address is text.
 */
export function* marksOf(text: string, isLink = false): Generator<Mark> {
  const star = finder(text, '*');
  const tick = finder(text, '`');
  const bracket = finder(text, ']');
  // the last destination looked for: every `[` before one `](` asks for the same
  let destination = -1;
  let destinationClose: number | undefined;

  /** Words between `from` and `to` that emphasis holds: some, no space at either end (`2 * 3` is a product). */
  const holds = (from: number, to: number) =>
    to < text.length && to > from && !isSpace(text[from]) && !isSpace(text[to - 1]);
  /** A `(destination)` at `at`. */
  const mark = (kind: Mark['kind'], start: number, from: number, to: number, at: number): Mark | undefined => {
    if (text[at] !== '(') return undefined;
    if (destination !== at) {
      destination = at;
      destinationClose = destinationEnd(text, at + 1);
    }
    const close = destinationClose;
    if (close === undefined) return undefined;
    return { kind, start, end: close + 1, text: text.slice(from, to), href: text.slice(at + 1, close) };
  };

  /** `![alt](src)` at `i`. */
  const imageAt = (i: number) => {
    if (text[i] !== '!' || text[i + 1] !== '[') return undefined;
    const e = bracket(i + 2);
    return mark('image', i, i + 2, e, e + 1);
  };

  const at = (i: number): Mark | undefined => {
    switch (text[i]) {
      case '*': {
        const n = text[i + 1] === '*' ? 2 : 1;
        const e = star(i + n);
        if (!holds(i + n, e) || (n === 2 && text[e + 1] !== '*')) return undefined;
        return { kind: n === 2 ? 'strong' : 'em', start: i, end: e + n, text: text.slice(i + n, e), href: '' };
      }
      case '`': {
        const e = tick(i + 1);
        if (e >= text.length || e === i + 1) return undefined;
        return { kind: 'code', start: i, end: e + 1, text: text.slice(i + 1, e), href: '' };
      }
      case '!':
        return imageAt(i);
      case '[': {
        // `[![alt](src)](href)`: a picture that is a link
        const picture = imageAt(i + 1);
        if (picture && text[picture.end] === ']') return mark('link', i, i + 1, picture.end, picture.end + 1);
        // `[[label]](href)` (a button-styled link, a story format's form) before `[label](href)`
        const e = bracket(i + 1);
        if (text[i + 1] === '[' && e > i + 2 && text[e + 1] === ']') {
          const button = mark('button', i, i + 2, e, e + 2);
          if (button) return button;
        }
        return e > i + 1 ? mark('link', i, i + 1, e, e + 1) : undefined;
      }
      case '<': {
        // `<https://…>`: the address is all between them
        const e = isLink ? undefined : addressStop(text, i + 1);
        if (!e || text[e] !== '>') return undefined;
        const address = text.slice(i + 1, e);
        return { kind: 'address', start: i, end: e + 1, text: address, href: address };
      }
      case 'h':
      case 'H': {
        if (isLink || (i > 0 && WordCharacter.test(text[i - 1]))) return undefined;
        const stop = addressStop(text, i);
        const e = stop && addressEnd(text, i + text.slice(i, i + 8).indexOf('//') + 2, stop);
        if (!e) return undefined;
        const address = text.slice(i, e);
        return { kind: 'address', start: i, end: e, text: address, href: address };
      }
    }
    return undefined;
  };
  for (let i = 0; i < text.length; ) {
    const m = at(i);
    if (m) yield m;
    i = m ? m.end : i + 1;
  }
}

const WordCharacter = /[\p{L}\p{N}_]/u;
/** What no address holds: it ends before one. */
const NotInAddress = /[\s<>`[\]"\\]/;
/** What ends a sentence, not an address. */
const Punctuation = ".,:;!?'*_~";

/** Where the address on the web that begins at `from` stops, by its characters alone; undefined: none begins there. */
function addressStop(text: string, from: number): number | undefined {
  if (!/^https?:\/\/[^\s<>`[\]"\\]/i.test(text.slice(from, from + 9))) return undefined;
  let i = from;
  while (i < text.length && !NotInAddress.test(text[i])) i++;
  return i;
}

/**
 * The end of an address whose host begins at `host`, what belongs to the sentence left out: the punctuation after it, a
 * `)` that nothing in it opened, a character reference (`&nbsp;`). Undefined: nothing is left. One pass back.
 */
function addressEnd(text: string, host: number, stop: number): number | undefined {
  let open = 0;
  for (let i = host; i < stop; i++) open += text[i] === '(' ? 1 : text[i] === ')' ? -1 : 0;
  let end = stop;
  for (; end > host; end--) {
    const c = text[end - 1];
    if (c === ')') {
      if (open >= 0) break;
      open++;
    } else if (c === ';') {
      let i = end - 2;
      while (i > host && /[a-z0-9#]/i.test(text[i])) i--;
      if (text[i] === '&') end = i + 1;
    } else if (!Punctuation.includes(c)) break;
  }
  return end > host ? end : undefined;
}

/** Parentheses in a destination, one in another at most this deep. */
const MaxDepth = 4;

/**
 * The `)` that ends the destination at `from`: no spaces, parentheses balanced (CommonMark), nested up to four deep (a
 * MolScript query a story encodes with `encodeURIComponent`, which leaves `(` and `)` as they are). Undefined: none. The
 * depth is what makes many of them linear: no more than `MaxDepth` begun without an end pass one place.
 */
function destinationEnd(text: string, from: number): number | undefined {
  let depth = 0;
  for (let i = from; i < text.length; i++) {
    const c = text[i];
    if (c === '(') {
      if (++depth > MaxDepth) return undefined;
    } else if (c === ')') {
      if (!depth) return i > from ? i : undefined;
      depth--;
    } else if (isSpace(c)) return undefined;
  }
  return undefined;
}
