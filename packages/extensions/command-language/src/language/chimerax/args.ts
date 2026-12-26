/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { chimeraxColor } from '../colors.js';
import { fail, nearest, type Span, warning } from '../diagnostics.js';
import type { Sel } from '../ir.js';
import { chimeraxText } from '../selection.js';
import type { Compiler } from '../table.js';
import { type ChimeraXUnit, HexColor, ShortHexDigits, specEnd } from './line.js';

// What follows a ChimeraX command's name, read from left to right: a specification, words, then keywords with a value.
// A keyword, as the command itself, may be cut short to what only it starts with.

/** The one of the words that a text is, or is the beginning of. */
export function oneOf(text: string, words: readonly string[]): string | undefined {
  const t = text.toLowerCase();
  const exact = words.find((w) => w.toLowerCase() === t);
  if (exact || !t) return exact;
  const some = words.filter((w) => w.toLowerCase().startsWith(t));
  return some.length === 1 ? some[0] : undefined;
}

/** A word or a quoted text of the line. */
export interface Token {
  readonly text: string;
  readonly at: Span;
}

export class ChimeraXArgs {
  #at = 0;

  constructor(
    readonly unit: ChimeraXUnit,
    readonly usage: string,
    readonly c: Compiler,
  ) {}

  get #text() {
    return this.unit.rest;
  }

  span(from: number, to: number): Span {
    return { from: this.unit.restAt + from, to: this.unit.restAt + to };
  }

  /** The next word, still there after. */
  peek(): Token | undefined {
    const m = /\s*(?:"([^"]*)"|'([^']*)'|(\S+))/y;
    m.lastIndex = this.#at;
    const found = m.exec(this.#text);
    if (!found) return undefined;
    const from = this.#at + /^\s*/.exec(found[0])![0].length;
    return { text: found[1] ?? found[2] ?? found[3], at: this.span(from, m.lastIndex) };
  }

  next(): Token | undefined {
    const t = this.peek();
    if (t) this.#at = t.at.to - this.unit.restAt;
    return t;
  }

  /** The next word where it is one of these, passed over. */
  word<T extends string>(words: readonly T[]): T | undefined {
    const t = this.peek();
    const found = t && (oneOf(t.text, words) as T | undefined);
    if (found) this.next();
    return found;
  }

  /** Whether the next word starts a specification with a symbol, or is joined to one. */
  #isSpec(end: number): boolean {
    const text = this.#text.slice(this.#at, end).trim();
    return /^[#/:@~(]/.test(text) || /[\s&|<>]/.test(text);
  }

  /** Whether the next word is one the command takes, whole or cut short, or a color. */
  #isWord(text: string, words: readonly string[], colors: boolean): boolean {
    return !!oneOf(text, words) || (colors && this.#colorAt() !== undefined);
  }

  /**
   * The specification here; none where the command's own words follow, or nothing. A bare word is one of these first,
   * then a specification.
   */
  spec(words: readonly string[] = [], colors = false): Sel | undefined {
    const token = this.peek();
    if (!token) return undefined;
    const from = token.at.from - this.unit.restAt;
    if (this.#isQuoted(from)) return this.#quoted(token, words, colors);
    HexColor.lastIndex = from;
    if (colors && HexColor.test(this.#text)) return undefined;
    const end = specEnd(this.#text, from, colors);
    if (end === from) return undefined;
    const source = this.#text.slice(from, end);
    const known = !this.#isSpec(end) && words.some((w) => w.toLowerCase() === token.text.toLowerCase());
    if (known) return undefined;
    try {
      const sel = chimeraxText(source, this.c.state, this.span(from, end));
      this.#at = end;
      return sel;
    } catch (e) {
      if (!this.#isSpec(end) && this.#isWord(token.text, words, colors)) return undefined;
      if (colors) this.#shortHex(token);
      throw e;
    }
  }

  readonly #isQuoted = (at: number) => /["']/.test(this.#text[at] ?? '');

  /** `color "/A" red`, `"My site"`: a specification or a saved name in quotes; none where it is a word or a color. */
  #quoted(token: Token, words: readonly string[], colors: boolean): Sel | undefined {
    const { text, at } = token;
    if (words.some((w) => w.toLowerCase() === text.toLowerCase()) || (colors && chimeraxColor(text))) return undefined;
    const named = this.c.state.name(text);
    let sel: Sel;
    try {
      sel = named ? { ...named.sel, text, dialect: 'chimerax' } : chimeraxText(text, this.c.state, at);
    } catch (e) {
      if (/^[#/:@~(]/.test(text)) throw e;
      return undefined;
    }
    this.next();
    return sel;
  }

  /** The specification here, or everything. */
  specOrAll(words: readonly string[] = [], colors = false): Sel {
    return this.spec(words, colors) ?? chimeraxText('all', this.c.state, this.unit.at);
  }

  /** Specifications that a command takes one after another: `/A:45@CA /A:60@CA`. */
  specs(): Sel[] {
    const out: Sel[] = [];
    for (;;) {
      const token = this.peek();
      if (!token || !/^[#/:@(~]/.test(token.text)) {
        const sel = token && /^\w/.test(token.text) ? this.#tryWord(token) : undefined;
        if (!sel) return out;
        out.push(sel);
        continue;
      }
      const from = token.at.from - this.unit.restAt;
      if (this.#isQuoted(from)) {
        out.push(this.#quoted(token, [], false)!);
        continue;
      }
      // a space ends one here
      const gap = /\s+(?=[#/:@(~])/g;
      gap.lastIndex = from;
      const cut = gap.exec(this.#text)?.index ?? this.#text.length;
      const end = specEnd(this.#text.slice(0, cut), from);
      if (end === from) return out;
      out.push(chimeraxText(this.#text.slice(from, end), this.c.state, this.span(from, end)));
      this.#at = end;
    }
  }

  #tryWord(token: Token): Sel | undefined {
    const from = token.at.from - this.unit.restAt;
    try {
      const sel = chimeraxText(token.text, this.c.state, token.at);
      this.#at = from + token.text.length;
      return sel;
    } catch {
      return undefined;
    }
  }

  /** The color here and where it ends: a name may be of several words (`light sea green`). */
  #colorAt(): { readonly rgb: number; readonly alpha: number; readonly end: number } | undefined {
    const rest = this.#text.slice(this.#at);
    const start = this.#at + /^\s*/.exec(rest)![0].length;
    const own = /^(?:"[^"]*"|'[^']*'|rgba?\([^)]*\))/i.exec(this.#text.slice(start))?.[0];
    const words = own
      ? [own]
      : (this.#text
          .slice(start)
          .match(/^\S+(?:\s+[a-z]+){0,2}/i)?.[0]
          .match(/\s*\S+/g) ?? []);
    for (let n = words.length; n > 0; n--) {
      const text = words.slice(0, n).join('');
      const color = chimeraxColor(text.replace(/^["']|["']$/g, ''));
      if (color) return { ...color, end: start + text.length };
    }
    return undefined;
  }

  /** `#888`: a model's number to ChimeraX, a color to whoever wrote it. */
  notAColor(text: string): void {
    this.#shortHex({ text, at: this.unit.at });
  }

  #shortHex(t: Token): void {
    ShortHexDigits.lastIndex = 0;
    if (!ShortHexDigits.test(t.text)) return;
    const hex = `#${t.text.slice(1).replace(/./g, '$&$&')}`;
    const line = this.unit.source.replace(new RegExp(`${t.text}(?!.*${t.text})`, 's'), hex);
    fail('argument', `'${t.text}' is a model’s number, not a color: write ${hex}.`, t.at, line);
  }

  /** `digits`: whether a `#888` here could be meant as a model. */
  color(digits = false): { readonly rgb: number; readonly alpha: number } {
    const color = this.#colorAt();
    // `#888` alone could be either; `#00f` is no model
    if (color) {
      const t = this.peek();
      if (t && digits) this.#shortHex(t);
      this.#at = color.end;
      return color;
    }
    const t = this.peek();
    if (!t) return fail('argument', `${this.unit.word} needs a color.`, this.unit.at, `Usage: ${this.usage}.`);
    if (/^(and|or|not)$/i.test(t.text)) this.left([]);
    this.#shortHex(t);
    // a word before the color that names no atoms: what it says of itself is the better answer
    if (/^\S+\s+\S/.test(this.#text.slice(this.#at).trimStart())) chimeraxText(t.text, this.c.state, t.at);
    return fail('argument', `'${t.text}' is not a color.`, t.at, 'Give a name (red, cornflower blue) or #ff8800.');
  }

  number(what: string): number {
    const t = this.next();
    if (!t) return fail('argument', `${what} needs a number.`, this.unit.at, `Usage: ${this.usage}.`);
    const v = Number(t.text);
    if (!t.text || !Number.isFinite(v)) fail('argument', `${what} is a number, not '${t.text}'.`, t.at);
    return v;
  }

  /** A number where the next word is one. */
  maybeNumber(): number | undefined {
    const t = this.peek();
    return t && /^[-+]?(\d+\.?\d*|\.\d+)$/.test(t.text) ? this.number('') : undefined;
  }

  /** The next word, which has to be there. */
  text(what: string): string {
    const t = this.next();
    return t ? t.text : fail('argument', `${what} needs a value.`, this.unit.at, `Usage: ${this.usage}.`);
  }

  bool(what: string): boolean {
    const t = this.next();
    if (t && /^(t|true|on|1|yes)$/i.test(t.text)) return true;
    if (t && /^(f|false|off|0|no)$/i.test(t.text)) return false;
    return fail('argument', `${what} is true or false${t ? `, not '${t.text}'` : ''}.`, t?.at ?? this.unit.at);
  }

  /** The keywords left, each with its value; `adorns` take one, change nothing here and are said. */
  options<T extends string>(
    take: Readonly<Record<T, () => void>>,
    adorns: Readonly<Record<string, string>> = {},
  ): void {
    const names = [...Object.keys(take), ...Object.keys(adorns)];
    for (let t = this.peek(); t; t = this.peek()) {
      const name = oneOf(t.text, names);
      if (!name) return this.left(names);
      this.next();
      if (Object.hasOwn(take, name)) take[name as T]();
      else {
        this.next();
        this.c.report(warning('unsupported-argument', `${name} is ignored: ${adorns[name]}`, t.at));
      }
    }
  }

  /** Nothing more is due. */
  end(): void {
    if (this.peek()) this.left([]);
  }

  /** An error for what is left. */
  left(names: readonly string[]): void {
    const t = this.peek()!;
    // `/A and :45`, `/A ligand`: joined the wrong way, which the specifications' language says best
    const rest = this.#text.slice(this.#at);
    if (/^\s*(and|or|not)\b/i.test(rest) || /^\s*[#/:@&|()~]/.test(rest)) {
      chimeraxText(this.#text, this.c.state, this.span(0, this.#text.length));
    }
    const near = nearest(t.text, names);
    const hint = near ? `Did you mean ${near}?` : names.length ? `It takes ${names.join(', ')}.` : '';
    fail(
      'unsupported-argument',
      `${this.unit.word} does not take '${t.text}' here.`,
      t.at,
      `${hint}${hint ? ' ' : ''}Usage: ${this.usage}.`,
    );
  }

  /** Said the first time in a Console: where the picture is not ChimeraX's. */
  once(key: string, message: string): void {
    const { said } = this.c.state.session;
    if (said.has(key)) return;
    said.add(key);
    this.c.report({ severity: 'note', code: 'unsupported-argument', message, at: this.unit.at });
  }
}
