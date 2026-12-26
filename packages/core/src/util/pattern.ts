/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Regular expressions of somebody else's, run without JavaScript's engine, which goes back over a text and may never
// end. A pattern is a program all of whose states run at once (Thompson, Pike), so a test takes letters times states.
// It says only whether it matches, and as `RegExp` does: the same escapes (Annex B's too), the same case.

/** Told of the steps a test takes; it throws to end one. */
export interface PatternMeter {
  spend(steps: number): void;
}

/** A regular expression JavaScript has and `Pattern` does not. */
export class PatternRefused extends Error {}

/** The most states a pattern may have, its counts written out and the ranges of its classes with them. */
export const MaxPatternStates = 2000;
const MaxDepth = 200;
/** The longest pattern, in letters: real ones have some hundred, and states end most before it. */
const MaxSource = 4000;
/** What reading a letter of one takes, in steps of a test. */
const StepsPerLetter = 100;

/** Characters from the first of each pair to the second, in order, apart. */
type Ranges = readonly number[];
const Last = 0x10ffff;

const enum Assert {
  Start,
  End,
  Word,
  NotWord,
}
type Node =
  | { readonly set: CharSet }
  | { readonly assert: Assert }
  | { readonly all: readonly Node[] }
  | { readonly any: readonly Node[] }
  | { readonly repeat: Node; readonly min: number; readonly max: number };

function merged(ranges: Ranges): Ranges {
  const pairs: [number, number][] = [];
  for (let i = 0; i < ranges.length; i += 2) pairs.push([ranges[i], ranges[i + 1]]);
  pairs.sort((a, b) => a[0] - b[0]);
  const out: number[] = [];
  for (const [from, to] of pairs) {
    if (out.length && from <= out[out.length - 1] + 1) out[out.length - 1] = Math.max(out[out.length - 1], to);
    else out.push(from, to);
  }
  return out;
}
/** Of `merged` ones. */
function without(ranges: Ranges): Ranges {
  const out: number[] = [];
  let from = 0;
  for (let i = 0; i < ranges.length; i += 2) {
    if (ranges[i] > from) out.push(from, ranges[i] - 1);
    from = ranges[i + 1] + 1;
  }
  if (from <= Last) out.push(from, Last);
  return out;
}
function isIn(ranges: Ranges, c: number): boolean {
  let lo = 0;
  let hi = ranges.length >> 1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (ranges[2 * mid + 1] < c) lo = mid + 1;
    else hi = mid;
  }
  return 2 * lo < ranges.length && ranges[2 * lo] <= c;
}

const Digits: Ranges = [48, 57];
const Words: Ranges = [48, 57, 65, 90, 95, 95, 97, 122];
/** With `iu` a word has what is an `s` and a `k` in another case. */
const WordsInAnyCase: Ranges = [...Words, 0x17f, 0x17f, 0x212a, 0x212a];
const Spaces: Ranges = [
  9, 13, 32, 32, 0xa0, 0xa0, 0x1680, 0x1680, 0x2000, 0x200a, 0x2028, 0x2029, 0x202f, 0x202f, 0x205f, 0x205f, 0x3000,
  0x3000, 0xfeff, 0xfeff,
];
const LineEnds: Ranges = [10, 10, 13, 13, 0x2028, 0x2029];
const isLineEnd = (c: number) => c === 10 || c === 13 || c === 0x2028 || c === 0x2029;

/** A character without its case, without the flag `u`: its upper case, where that is one character and no ASCII. */
function upperOf(c: number): number {
  const s = String.fromCharCode(c).toUpperCase();
  if (s.length !== 1) return c;
  const u = s.charCodeAt(0);
  return c >= 128 && u < 128 ? c : u;
}
const one = (s: string, c: number) => {
  const p = s.codePointAt(0)!;
  return s.length === (p > 0xffff ? 2 : 1) ? p : c;
};
/** Those whose upper cases are the same several letters (Unicode 15.1). */
const Folds = new Map([
  [0x1fd3, 0x390],
  [0x1fe3, 0x3b0],
  [0xfb05, 0xfb06],
]);
/** With it: Unicode's simple case folding, from the cases there are. */
function foldOf(c: number): number {
  const fold = Folds.get(c);
  if (fold) return fold;
  // (the dotless and the dotted `i` are nobody's other case)
  if (c === 0x130 || c === 0x131) return c;
  const upper = one(String.fromCodePoint(c).toUpperCase(), c);
  const lower = one(String.fromCodePoint(upper).toLowerCase(), upper);
  // (a letter whose upper case is itself, as `ẞ`, has only a lower one)
  return lower;
}

/** The characters that are one in any case, by each of them; those alone are left out. Made at the first one asked. */
const alike = (canonical: (c: number) => number, last: number) => {
  let by: Map<number, readonly number[]> | undefined;
  return (c: number) => {
    if (!by) {
      const groups = new Map<number, number[]>();
      for (let x = 0; x <= last; x++) {
        const k = canonical(x);
        if (k === x) continue;
        const group = groups.get(k);
        if (group) group.push(x);
        else groups.set(k, [k, x]);
      }
      by = new Map([...groups.values()].flatMap((g) => g.map((x) => [x, g] as const)));
    }
    return by.get(c);
  };
};
/** (No letter after it has a case.) */
const LastCased = 0x1ffff;
const AlikeUpper = alike(upperOf, 0xffff);
const AlikeFolded = alike(foldOf, LastCased);

type Case = 'exact' | 'upper' | 'folded';

class CharSet {
  /** Of each ASCII character: not asked yet, not in it, in it. */
  readonly #ascii = new Uint8Array(128);

  constructor(
    readonly ranges: Ranges,
    private readonly isNot: boolean,
    private readonly by: Case,
  ) {}

  has(c: number): boolean {
    if (c >= 128) return this.#has(c);
    return (this.#ascii[c] ||= this.#has(c) ? 2 : 1) === 2;
  }

  #has(c: number): boolean {
    let is = isIn(this.ranges, c);
    if (!is && this.by !== 'exact') {
      if (c < 128 && this.by === 'upper') {
        // (no other character is an ASCII one in upper case)
        const l = c | 32;
        is = l >= 97 && l <= 122 && isIn(this.ranges, c ^ 32);
      } else is = !!(this.by === 'upper' ? AlikeUpper : AlikeFolded)(c)?.some((x) => isIn(this.ranges, x));
    }
    return is !== this.isNot;
  }
}

const code = (c: string) => c.charCodeAt(0);
const Controls: Readonly<Record<string, number>> = { t: 9, n: 10, v: 11, f: 12, r: 13 };
const isDigit = (c: string | undefined) => c !== undefined && c >= '0' && c <= '9';
const isOctal = (c: string | undefined) => c !== undefined && c >= '0' && c <= '7';

class Parser {
  #at = 0;
  #depth = 0;
  readonly #names = new Set<string>();
  readonly #letters = new Map<number, Node>();
  readonly #groups: number;
  readonly #isNamed: boolean;
  readonly #isUnicode: boolean;
  readonly #case: Case;

  constructor(
    private readonly source: string,
    private readonly flags: string,
  ) {
    this.#isUnicode = flags.includes('u');
    this.#case = !flags.includes('i') ? 'exact' : this.#isUnicode ? 'folded' : 'upper';
    // (a number after a backslash is a group where there are so many, else a character)
    let groups = 0;
    let isNamed = false;
    for (let i = 0, isClass = false; i < source.length; i++) {
      const c = source[i];
      if (c === '\\') i++;
      else if (isClass) isClass = c !== ']';
      else if (c === '[') isClass = true;
      else if (c === '(') {
        const isName = /^\(\?<[^=!]/.test(source.slice(i, i + 4));
        isNamed ||= isName;
        if (isName || source[i + 1] !== '?') groups++;
      }
    }
    this.#groups = groups;
    this.#isNamed = isNamed;
  }

  read(): Node {
    const node = this.#choice();
    if (this.#at < this.source.length) throw this.#wrong("a ')' with no '('");
    return node;
  }

  #wrong(why: string) {
    return new SyntaxError(`${why}, at ${this.#at + 1}`);
  }
  #refused(what: string) {
    return new PatternRefused(`it has ${what}`);
  }
  get #next(): string | undefined {
    return this.source[this.#at];
  }
  #takes(text: string): boolean {
    if (!this.source.startsWith(text, this.#at)) return false;
    this.#at += text.length;
    return true;
  }

  #choice(): Node {
    if (++this.#depth > MaxDepth) throw this.#refused(`more than ${MaxDepth} groups in one another`);
    const any = [this.#sequence()];
    while (this.#takes('|')) any.push(this.#sequence());
    this.#depth--;
    return any.length === 1 ? any[0] : { any };
  }

  #sequence(): Node {
    const all: Node[] = [];
    while (this.#next !== undefined && this.#next !== '|' && this.#next !== ')') {
      const node = this.#part();
      const count = this.#count();
      if (count && 'assert' in node) throw this.#wrong('nothing to repeat');
      all.push(count ? { repeat: node, min: count[0], max: count[1] } : node);
    }
    return { all };
  }

  /** `*`, `+`, `?`, `{2,3}`, lazy or not. */
  #count(): readonly [number, number] | undefined {
    const at = this.#at;
    let count: readonly [number, number] | undefined;
    if (this.#takes('*')) count = [0, Infinity];
    else if (this.#takes('+')) count = [1, Infinity];
    else if (this.#takes('?')) count = [0, 1];
    else if (this.#takes('{')) {
      const min = this.#digits();
      let max = min;
      if (min !== '' && this.#takes(',')) max = this.#digits() || 'Infinity';
      if (min === '' || !this.#takes('}')) {
        this.#at = at;
        if (this.#isUnicode) throw this.#wrong("a '{' that is no count");
        return undefined;
      }
      count = [+min, +max];
      if (count[0] > count[1]) throw this.#wrong('a count that ends before it begins');
    }
    if (count) this.#takes('?');
    return count;
  }
  #digits(): string {
    const from = this.#at;
    while (isDigit(this.#next)) this.#at++;
    return this.source.slice(from, this.#at);
  }

  #setOf(ranges: Ranges, isNot = false): Node {
    return { set: new CharSet(merged(ranges), isNot, this.#case) };
  }

  #setOfLetter(c: number): Node {
    let node = this.#letters.get(c);
    if (!node) this.#letters.set(c, (node = this.#setOf([c, c])));
    return node;
  }

  /** The next character as it is, two halves of one together with the flag `u`. */
  #letter(): number {
    const c = this.#isUnicode ? this.source.codePointAt(this.#at)! : this.source.charCodeAt(this.#at);
    this.#at += c > 0xffff ? 2 : 1;
    return c;
  }

  #part(): Node {
    const c = this.#next!;
    if (this.#takes('(')) return this.#group();
    if (this.#takes('[')) return this.#class();
    if (this.#takes('\\')) return this.#escape();
    if (this.#takes('^')) return { assert: Assert.Start };
    if (this.#takes('$')) return { assert: Assert.End };
    if (this.#takes('.')) return this.flags.includes('s') ? this.#setOf([0, Last]) : this.#setOf(without(LineEnds));
    if (c === '*' || c === '+' || c === '?') throw this.#wrong('nothing to repeat');
    if (c === '{') {
      if (this.#count()) throw this.#wrong('nothing to repeat');
    } else if (this.#isUnicode && (c === ']' || c === '}')) throw this.#wrong(`a '${c}' alone`);
    return this.#setOfLetter(this.#letter());
  }

  #group(): Node {
    if (this.#takes('?')) {
      if (this.#takes('=') || this.#takes('!')) throw this.#refused("a look ahead, '(?=' or '(?!'");
      if (this.#takes('<=') || this.#takes('<!')) throw this.#refused("a look behind, '(?<=' or '(?<!'");
      if (this.#takes('<')) {
        const name = /^[A-Za-z_$][\w$]*>/.exec(this.source.slice(this.#at, this.#at + 100))?.[0];
        if (!name) throw this.#refused('a group with a name that is not read');
        // (in two alternatives it may be, in the newest engines alone)
        if (this.#names.has(name)) throw this.#refused('two groups of one name');
        this.#names.add(name);
        this.#at += name.length;
      } else if (!this.#takes(':')) {
        if (/^[ims-]*:/.test(this.source.slice(this.#at, this.#at + 8)))
          throw this.#refused("flags in a group, '(?i:'");
        throw this.#wrong('a group that is none');
      }
    }
    const node = this.#choice();
    if (!this.#takes(')')) throw this.#wrong("a '(' with no ')'");
    return node;
  }

  /** `\d` and its like, in a class or not. */
  #kind(): Ranges | undefined {
    const c = this.#next;
    const words = this.#case === 'folded' ? merged(WordsInAnyCase) : Words;
    const ranges = c && { d: Digits, D: Digits, s: Spaces, S: Spaces, w: words, W: words }[c];
    if (!ranges) {
      if (this.#isUnicode && (c === 'p' || c === 'P')) throw this.#refused(`'\\${c}', a property of Unicode`);
      return undefined;
    }
    this.#at++;
    return c === c.toLowerCase() ? ranges : without(ranges);
  }

  #escape(): Node {
    const c = this.#next;
    if (c === undefined) throw this.#wrong('a backslash at the end');
    if (this.#takes('b')) return { assert: Assert.Word };
    if (this.#takes('B')) return { assert: Assert.NotWord };
    const kind = this.#kind();
    if (kind) return this.#setOf(kind);
    if (c >= '1' && c <= '9') {
      const at = this.#at;
      const group = +this.#digits();
      if (group <= this.#groups) throw this.#refused(`a group's text again, '\\${group}'`);
      this.#at = at;
    }
    if (c === 'k' && this.#isNamed) throw this.#refused("a group's text again, '\\k'");
    return this.#setOfLetter(this.#character(false));
  }

  /** The character of an escape, as JavaScript reads it: what is none is the letter itself, but with `u`. */
  #character(isInClass: boolean): number {
    const c = this.#next!;
    const at = this.#at;
    if (Object.hasOwn(Controls, c)) {
      this.#at++;
      return Controls[c];
    }
    if (c === 'c') {
      const l = this.source[at + 1];
      if (l !== undefined && (/[a-z]/i.test(l) || (isInClass && !this.#isUnicode && /[0-9_]/.test(l)))) {
        this.#at += 2;
        return code(l) % 32;
      }
      if (this.#isUnicode) throw this.#wrong("a '\\c' with no letter");
      // (the backslash is a letter, the `c` the next one)
      return 92;
    }
    if (isDigit(c)) {
      if (this.#isUnicode) {
        if (c !== '0' || isDigit(this.source[at + 1])) throw this.#wrong('a number after a backslash');
        this.#at++;
        return 0;
      }
      if (isOctal(c)) {
        let value = 0;
        while (isOctal(this.#next) && this.#at < at + 3 && value * 8 + +this.#next! < 256)
          value = value * 8 + +this.source[this.#at++];
        return value;
      }
    }
    if (c === 'x' || c === 'u') {
      this.#at++;
      const value = this.#hex(c === 'x' ? 2 : 4);
      if (value !== undefined) return value;
      if (this.#isUnicode) throw this.#wrong(`a '\\${c}' with no number`);
      return code(c);
    }
    if (this.#isUnicode) {
      if (!/[\^$\\.*+?()[\]{}|/]/.test(c) && !(isInClass && c === '-')) throw this.#wrong(`'\\${c}' is nothing`);
    } else if (c === 'k' && this.#isNamed) throw this.#wrong("'\\k' is nothing");
    return this.#letter();
  }

  #hex(digits: number): number | undefined {
    const rest = this.source.slice(this.#at, this.#at + digits);
    if (rest.length === digits && /^[0-9a-f]+$/i.test(rest)) {
      this.#at += digits;
      const value = parseInt(rest, 16);
      if (digits === 2 || !this.#isUnicode || value < 0xd800 || value > 0xdbff) return value;
      // (two halves of one character)
      const low = /^\\u(d[c-f][0-9a-f]{2})/i.exec(this.source.slice(this.#at, this.#at + 6))?.[1];
      if (!low) return value;
      this.#at += 6;
      return ((value - 0xd800) << 10) + (parseInt(low, 16) - 0xdc00) + 0x10000;
    }
    if (digits !== 4 || !this.#isUnicode || this.#next !== '{') return undefined;
    const end = this.source.indexOf('}', this.#at);
    const text = this.source.slice(this.#at + 1, end);
    if (end < 0 || !/^[0-9a-f]+$/i.test(text) || parseInt(text, 16) > Last) return undefined;
    this.#at = end + 1;
    return parseInt(text, 16);
  }

  #class(): Node {
    const isNot = this.#takes('^');
    const ranges: number[] = [];
    // (a kind, `\d`, is no end of a range: `[a-\d]` is an `a`, a `-` and the digits)
    const item = (): Ranges | number => {
      if (!this.#takes('\\')) return this.#letter();
      if (this.#next === undefined) throw this.#wrong('a backslash at the end');
      if (this.#takes('b')) return 8;
      return this.#kind() ?? this.#character(true);
    };
    const add = (x: Ranges | number) => {
      if (typeof x === 'number') ranges.push(x, x);
      else ranges.push(...x);
    };
    while (!this.#takes(']')) {
      if (this.#next === undefined) throw this.#wrong("a '[' with no ']'");
      const from = item();
      if (this.#next !== '-' || this.source[this.#at + 1] === ']' || this.source[this.#at + 1] === undefined) {
        add(from);
        continue;
      }
      this.#at++;
      const to = item();
      if (typeof from === 'number' && typeof to === 'number') {
        if (from > to) throw this.#wrong('a range that ends before it begins');
        ranges.push(from, to);
      } else {
        if (this.#isUnicode) throw this.#wrong('a range from or to more than one character');
        add(from);
        add(45);
        add(to);
      }
    }
    return this.#setOf(ranges, isNot);
  }
}

const enum Op {
  Set,
  Split,
  Jump,
  Assert,
  Match,
}

export class Pattern {
  readonly source: string;
  readonly flags: string;
  /** Its states, the ranges of its classes with them: what a letter can take. */
  readonly size: number;

  readonly #ops: number[] = [];
  /** Where a state goes; the set, or what is asserted. */
  readonly #to: number[] = [];
  readonly #or: number[] = [];
  readonly #sets: CharSet[] = [];
  readonly #isUnicode: boolean;
  readonly #isByLine: boolean;
  readonly #words: Ranges;

  #now: Int32Array;
  #next: Int32Array;
  /** The turn each state was last reached in: once a letter. */
  readonly #reached: Float64Array;
  readonly #stack: number[] = [];
  #count = 0;
  #turn = 0;
  #steps = 0;

  /**
   * Throws a `SyntaxError` for no regular expression, a `PatternRefused` for one it does not take. The meter is told what
   * reading it takes, before it is read.
   */
  constructor(source: string, flags = '', meter?: PatternMeter) {
    this.source = source;
    // (`g` and `y` say where the next match begins, `d` what is told of one)
    this.flags = flags;
    const shown = `The pattern '${source.length > 60 ? `${source.slice(0, 60)}…` : source}'`;
    if (source.length > MaxSource)
      throw new PatternRefused(`${shown} is not taken: it has ${source.length} letters, ${MaxSource} at most`);
    meter?.spend(source.length * StepsPerLetter);
    try {
      if (!/^[dgimsuvy]*$/.test(flags) || new Set(flags).size < flags.length)
        throw new SyntaxError(`the flags '${flags.slice(0, 20)}' are none`);
      if (flags.includes('v')) throw new PatternRefused("it has the flag 'v'");
      this.#isUnicode = flags.includes('u');
      this.#isByLine = flags.includes('m');
      this.#words = this.#isUnicode && flags.includes('i') ? merged(WordsInAnyCase) : Words;
      this.size = this.#write(new Parser(source, flags).read());
    } catch (e) {
      if (e instanceof SyntaxError) throw new SyntaxError(`${shown} is not one: ${e.message}`);
      if (e instanceof PatternRefused) throw new PatternRefused(`${shown} is not taken: ${e.message}`);
      throw e;
    }
    const n = this.#ops.length;
    this.#now = new Int32Array(n);
    this.#next = new Int32Array(n);
    this.#reached = new Float64Array(n);
  }

  /** The program of `root`; its size. */
  #write(root: Node): number {
    let work = 0;
    const spend = (n: number) => {
      // (what writes no state counts too: `((){999}){999}`)
      work += n;
      if (work > MaxPatternStates) throw new PatternRefused(`it is larger than ${MaxPatternStates} states`);
    };
    const put = (op: Op, to = 0, or = 0) => {
      this.#ops.push(op);
      this.#to.push(to);
      this.#or.push(or);
      return this.#ops.length - 1;
    };
    const index = new Map<CharSet, number>();
    const write = (node: Node): void => {
      spend(1);
      if ('set' in node) {
        let i = index.get(node.set);
        if (i === undefined) {
          index.set(node.set, (i = this.#sets.push(node.set) - 1));
          spend(node.set.ranges.length >> 1);
        }
        put(Op.Set, i);
      } else if ('assert' in node) put(Op.Assert, node.assert);
      else if ('all' in node) node.all.forEach(write);
      else if ('any' in node) {
        const ends: number[] = [];
        node.any.forEach((n, i) => {
          const isLast = i === node.any.length - 1;
          const split = isLast ? -1 : put(Op.Split, this.#ops.length + 1);
          write(n);
          if (isLast) return;
          ends.push(put(Op.Jump));
          this.#or[split] = this.#ops.length;
        });
        for (const e of ends) this.#to[e] = this.#ops.length;
      } else {
        for (let i = 0; i < node.min; i++) write(node.repeat);
        if (node.max === Infinity) {
          const split = put(Op.Split, this.#ops.length + 1);
          write(node.repeat);
          put(Op.Jump, split);
          this.#or[split] = this.#ops.length;
        } else {
          const splits: number[] = [];
          for (let i = node.min; i < node.max; i++) {
            splits.push(put(Op.Split, this.#ops.length + 1));
            write(node.repeat);
          }
          for (const s of splits) this.#or[s] = this.#ops.length;
        }
      }
    };
    write(root);
    put(Op.Match);
    return work;
  }

  /** Whether it matches somewhere in `text`. The meter is told as it goes, about every 4,000 steps. */
  test(text: string, meter?: PatternMeter): boolean {
    this.#steps = 0;
    this.#count = 0;
    this.#turn++;
    let is = false;
    let at = 0;
    for (;;) {
      if ((is = this.#reach(this.#now, 0, text, at)) || at >= text.length) break;
      const c = this.#isUnicode ? text.codePointAt(at)! : text.charCodeAt(at);
      at += c > 0xffff ? 2 : 1;
      const now = this.#now;
      const count = this.#count;
      this.#now = this.#next;
      this.#next = now;
      this.#count = 0;
      this.#turn++;
      this.#steps += count + 1;
      for (let i = 0; i < count && !is; i++)
        if (this.#sets[this.#to[now[i]]].has(c)) is = this.#reach(this.#now, now[i] + 1, text, at);
      if (is) break;
      if (meter && this.#steps > 4000) {
        meter.spend(this.#steps);
        this.#steps = 0;
      }
    }
    meter?.spend(this.#steps);
    return is;
  }

  /** The states that wait for a letter from `state` on, into `list`; whether the end is one of them. */
  #reach(list: Int32Array, state: number, text: string, at: number): boolean {
    const stack = this.#stack;
    stack.length = 0;
    stack.push(state);
    while (stack.length) {
      const s = stack.pop()!;
      if (this.#reached[s] === this.#turn) continue;
      this.#reached[s] = this.#turn;
      this.#steps++;
      switch (this.#ops[s]) {
        case Op.Match:
          return true;
        case Op.Set:
          list[this.#count++] = s;
          break;
        case Op.Split:
          stack.push(this.#or[s], this.#to[s]);
          break;
        case Op.Jump:
          stack.push(this.#to[s]);
          break;
        default:
          if (this.#holds(this.#to[s], text, at)) stack.push(s + 1);
      }
    }
    return false;
  }

  #holds(assert: Assert, text: string, at: number): boolean {
    if (assert === Assert.Start) return at === 0 || (this.#isByLine && isLineEnd(text.charCodeAt(at - 1)));
    if (assert === Assert.End) return at === text.length || (this.#isByLine && isLineEnd(text.charCodeAt(at)));
    const isWord = (i: number) => i >= 0 && i < text.length && isIn(this.#words, text.charCodeAt(i));
    return (isWord(at - 1) !== isWord(at)) === (assert === Assert.Word);
  }

  toString(): string {
    return `/${this.source}/${this.flags}`;
  }
}
