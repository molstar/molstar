/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Pattern, PatternRefused } from '../pattern.js';

/**
 * What `RegExp` says. With `u` it is asked from each character on: V8 looks for a match in the middle of one too, and
 * passes one over (`/\B/u` is in 'a😀x', `/[^a]$/u` not in '😀').
 */
function tests(regex: RegExp, text: string): boolean {
  if (!regex.unicode) return regex.test(text);
  const from = new RegExp(regex.source, `${regex.flags}y`);
  for (let at = 0; at <= text.length; at += (text.codePointAt(at) ?? 0) > 0xffff ? 2 : 1) {
    from.lastIndex = at;
    if (from.test(text)) return true;
  }
  return false;
}
/** Both answers for each text, those that differ. */
function differing(source: string, flags: string, texts: readonly string[]): string[] {
  const regex = new RegExp(source, flags);
  const own = new Pattern(source, flags);
  return texts.filter((t) => tests(regex, t) !== own.test(t)).map((t) => `/${source}/${flags} on ${JSON.stringify(t)}`);
}
const letters = (codes: readonly number[]) => codes.map((c) => String.fromCodePoint(c));

const Texts = [
  '',
  'a',
  'A',
  'x',
  'X41',
  'A4',
  '41',
  'CA',
  'C1*',
  'HOH',
  'ab',
  'aab',
  'abab',
  'a-b',
  'a_b 1',
  'a\nb',
  '\n',
  '\r\n',
  'k',
  'K',
  '\u212a',
  's',
  '\u017f',
  '\\',
  '\\c',
  '\u0001',
  '\b',
  '\0',
  '\u000b',
  '{',
  '}',
  ']',
  'a{',
  'a{1,',
  'a{,2}',
  'x{2}',
  'xx',
  '8',
  '\u2028',
  '\ufeff',
  'é',
  'É',
  'ß',
  'ẞ',
  '\u{1f600}',
  '\ud83d',
  '\u{10400}',
  '\u{10428}',
  'µ',
  'μ',
  'alpha chain',
  'ATP synthase subunit alpha',
  '1,2,33',
  "O5'",
  '-',
  'a-',
  '^',
  'k1',
]; // prettier-ignore

describe('says what RegExp says', () => {
  it.each([
    '^(\\X41|X41)+$',
    '^([\\X41]|4)+$',
    '\\U0041',
    '\\x41',
    '\\x4',
    '\\u0041',
    '\\u004',
    '\\u{2}',
    '\\cA',
    '\\c',
    '\\c1',
    '[\\c]',
    '[\\c1]',
    '[\\c_]',
    '\\1',
    '\\8',
    '\\12',
    '\\400',
    '\\0',
    '\\08',
    '[\\1]',
    '[\\8]',
    '[\\b]',
    '[\\B]',
    '\\k',
    '\\a',
    '\\-',
    '\\/',
    '\\p{L}',
    '[a-\\d]',
    '[\\d-a]',
    '[-a]',
    '[a-]',
    '[]',
    '[^]',
    '[^a]',
    '[\\]]',
    '[]a]',
    ']',
    '}',
    '{',
    'a{',
    'a{,2}',
    'a{1',
    '{,2}',
    'x{2}',
    'x{0}',
    'x{1,}?',
    'x??',
    'x*?$',
    '.',
    '^.$',
    '^',
    '$',
    '',
    '()',
    '(|a)+$',
    '(a*)*$',
    '(a*){3}b',
    '(?:^a|b){2}',
    '(\\b|a)*b',
    '\\bb',
    '\\Bb',
    '\\b',
    '\\B',
    '\\s',
    '\\S',
    '\\w',
    '\\W',
    '[\\W]',
    '[^\\W]',
    '[\\s\\S]',
    '(?<n>a)b',
    'a|',
    '|',
    'A(?:|B)',
    "O5'$",
    '^(\\d+,)*\\d+$',
    '(C[0-9]?)+',
    '.*alpha.*',
    '^$',
    '^a$',
    'b$',
    '\\n',
    '[k]',
    '[^k]',
    'k',
    's',
    'µ',
    'ß',
    'é',
    '[à-ê]',
    '[^é]',
    '\ud83d',
    '\u{1f600}',
    '[\u{1f600}]',
    '^..$',
  ])('%s', (s) => {
    for (const flags of ['', 'i', 's', 'm', 'im', 'ims']) expect(differing(s, flags, Texts)).toEqual([]);
  }); // prettier-ignore

  it.each([
    '\\u{41}',
    '\\u{1f600}',
    '\\ud83d\\ude00',
    '\\ud83d',
    '^.$',
    '[^a]',
    '[\u{1f600}-\u{1f601}]',
    '\u{10400}',
    '[\u{10400}]',
    '\\w',
    '\\W',
    '[^\\w]',
    '[\\W]',
    '\\b',
    '\\Bk',
    '[a\\-b]',
    '\\0',
    '\\/',
    '\\cA',
    's',
    'k',
    '[^s]',
    'ß',
    'µ',
    '\\d{1,2}',
    '\\s',
  ])('with u: %s', (s) => {
    for (const flags of ['u', 'iu', 'mu', 'su']) expect(differing(s, flags, Texts)).toEqual([]);
  }); // prettier-ignore

  it('is none where RegExp takes none', () => {
    for (const [s, f] of [
      ['(', ''],
      [')', ''],
      ['*', ''],
      ['a**', ''],
      ['a{2}{3}', ''],
      ['{2}', ''],
      ['a{3,2}', ''],
      ['^*', ''],
      ['\\b+', ''],
      ['[', ''],
      ['[b-a]', ''],
      ['\\', ''],
      ['[\\', ''],
      ['(?a)', ''],
      ['(?<n>a)\\k', ''],
      ['a', 'ii'],
      ['a', 'q'],
      ['{', 'u'],
      ['}', 'u'],
      [']', 'u'],
      ['\\a', 'u'],
      ['\\-', 'u'],
      ['\\8', 'u'],
      ['[\\1]', 'u'],
      ['\\00', 'u'],
      ['\\c', 'u'],
      ['\\x4', 'u'],
      ['\\u{110000}', 'u'],
      ['[a-\\d]', 'u'],
    ]) {
      expect(() => new RegExp(s, f), `${s} ${f}`).toThrow();
      expect(() => new Pattern(s, f), `${s} ${f}`).toThrow();
    }
  }); // prettier-ignore

  it('every character in any case', () => {
    // (a spread of them here, all below)
    const some = [
      0, 0x41, 0x4b, 0x53, 0xb5, 0xdf, 0xff, 0x130, 0x131, 0x17f, 0x1c5, 0x345, 0x390, 0x3a3, 0x3c2, 0x1e9e, 0x1fd3,
      0x1f88, 0x2126, 0x212a, 0x212b, 0xfb05, 0x10400, 0x1e900,
    ]; // prettier-ignore
    const all = letters(some.flatMap((c) => [c, ...casesOf(c)]));
    for (const l of all) for (const flags of ['i', 'iu']) expect(differing(`^[${l}]$`, flags, all)).toEqual([]);
  });
});

function casesOf(c: number): number[] {
  const s = String.fromCodePoint(c);
  return [s.toLowerCase(), s.toUpperCase(), s.toUpperCase().toLowerCase(), s.toLowerCase().toUpperCase()].flatMap((x) =>
    [...x].map((l) => l.codePointAt(0)!),
  );
}

describe('is refused, by what it has', () => {
  it.each([
    ['^(?=C)', '', 'a look ahead'],
    ['^(?!HOH$).*$', '', 'a look ahead'],
    ['(?<!C)A', '', 'a look behind'],
    ['(a)\\1', '', "a group's text again"],
    ['(?<n>a)\\k<n>', '', "a group's text again"],
    ['\\p{L}', 'u', 'a property of Unicode'],
    ['(?i:a)', '', 'flags in a group'],
    ['a', 'v', "the flag 'v'"],
    ['a{3000}', '', 'larger than 2000 states'],
    ['(a{0,50}){50}', '', 'larger than'],
    [`a{1,${'9'.repeat(60)}}`, '', 'larger than'],
    ['(((((){999}){999}){999}){999})', '', 'larger than'],
    ['('.repeat(1500) + ')'.repeat(1500), '', 'groups in one another'],
    ['a'.repeat(3_900_000), 'iu', 'has 3900000 letters, 4000 at most'],
    ['(?<a>x(?<a>y))', '', 'two groups of one name'],
    ['(?<a>x)|(?<a>y)', '', 'two groups of one name'],
    [`[${letters(Array.from({ length: 3000 }, (_, i) => 200 + 2 * i)).join('')}]`, '', 'larger than'],
  ])('%s', (s, flags, why) => {
    expect(() => new Pattern(s, flags)).toThrow(PatternRefused);
    expect(() => new Pattern(s, flags)).toThrow(why);
  });
});

it('takes letters times states, whatever the pattern', () => {
  let steps = 0;
  const meter = { spend: (n: number) => void (steps += n) };
  const text = `${'a'.repeat(2000)}!`;
  for (const s of ['^(a+)+$', '^(a|a)*$', '^(a|aa)+$', '^(a{1,30})+$', '.*.*.*.*x', '(a?){30}b$']) {
    steps = 0;
    const p = new Pattern(s);
    expect(p.test(text, meter)).toBe(false);
    expect(steps, s).toBeLessThan(text.length * (2 * p.size + 4));
  }
  const stop = {
    spend: () => {
      throw new Error('enough');
    },
  }; // prettier-ignore
  expect(() => new Pattern('(a|b)*c').test(text, stop)).toThrow('enough');
  // reading one is work too, counted before it is done
  expect(() => new Pattern('(', '', stop)).toThrow('enough');
  steps = 0;
  new Pattern('[abc]'.repeat(100), '', meter);
  expect(steps).toBe(50_000);
});

const random = (from: number) => {
  let seed = from;
  const below = (n: number) => {
    seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
    return (seed >> 8) % n;
  };
  return { below, pick: <T>(of: readonly T[]) => of[below(of.length)] };
};

/** Patterns of a grammar, and of pieces in any order: what differs, and how many both take. */
function fuzz(count: number, seed: number) {
  const { below, pick } = random(seed);
  const atoms = [
    'a',
    'b',
    'A',
    'k',
    's',
    '\u017f',
    'é',
    '.',
    '\\w',
    '\\W',
    '\\d',
    '\\S',
    '[ab]',
    '[^a]',
    '[a-k]',
    '[^\\s]',
    '\\b',
    '\\B',
    '^',
    '$',
    '\\n',
    '-',
    '1',
    '\\x61',
    '\\u0062',
    '[\\W\\d]',
    '\u{1f600}',
  ]; // prettier-ignore
  const pieces = [
    ...atoms,
    '(',
    ')',
    '(?:',
    '|',
    '*',
    '+',
    '?',
    '{2}',
    '{1,2}',
    '{,2}',
    '{',
    '}',
    '[',
    ']',
    '[^',
    '\\',
    '\\1',
    '\\c',
    '\\x',
    '\\X',
    '\\u',
    '\\0',
    '\\8',
    '4',
    'c',
    ',',
    '\\-',
    '\\]',
  ]; // prettier-ignore
  const sequence = (depth: number): string =>
    Array.from({ length: below(5) }, () => {
      const atom =
        depth < 3 && !below(3) ? `(${pick(['', '?:'])}${sequence(depth + 1)}|${sequence(depth + 1)})` : pick(atoms);
      return atom + (below(3) ? '' : pick(['*', '+', '?', '{2}', '{0,2}', '{1,}', '*?', '+?']));
    }).join(''); // prettier-ignore
  const alphabet = [...'aabbAkKsS1 -\n_4cxX\\{', '\u017f', '\u212a', 'é', 'É', '\u{1f600}', '\ud83d', '\0'];
  const wrong: string[] = [];
  let taken = 0;
  for (let i = 0; i < count; i++) {
    const source = below(2) ? sequence(0) : Array.from({ length: 1 + below(7) }, () => pick(pieces)).join('');
    const flags = pick(['', 'i', 'm', 's', 'u', 'iu', 'im']);
    let regex: RegExp | undefined;
    let own: Pattern | undefined;
    try {
      regex = new RegExp(source, flags);
    } catch {
      // no pattern
    }
    try {
      own = new Pattern(source, flags);
    } catch (e) {
      if (regex && !(e instanceof PatternRefused)) wrong.push(`/${source}/${flags} is one: ${(e as Error).message}`);
      continue;
    }
    if (!regex) {
      wrong.push(`/${source}/${flags} is none`);
      continue;
    }
    taken++;
    for (let t = 0; t < 8; t++) {
      const text = Array.from({ length: below(7) }, () => pick(alphabet)).join('');
      if (tests(regex, text) !== own.test(text)) wrong.push(`/${source}/${flags} on ${JSON.stringify(text)}`);
    }
  }
  return { wrong: wrong.slice(0, 20), taken };
}

describe('patterns made at random', () => {
  it('some', () => {
    const { wrong, taken } = fuzz(4000, 7);
    expect(wrong).toEqual([]);
    expect(taken).toBeGreaterThan(1500);
  });

  it('many', { tags: ['heavy'] }, () => expect(fuzz(1_000_000, 11).wrong).toEqual([]));

  it('every character that has a case, in any', { tags: ['heavy'] }, () => {
    const wrong: string[] = [];
    for (const flags of ['i', 'iu'])
      for (let c = 0; c <= (flags === 'i' ? 0xffff : 0x1ffff); c++) {
        const cases = letters([...new Set([c, ...casesOf(c)])]);
        if (cases.length === 1 || (c >= 0xd800 && c < 0xe000)) continue;
        for (const l of cases) {
          const source = `^\\u${flags === 'i' ? l.charCodeAt(0).toString(16).padStart(4, '0') : `{${l.codePointAt(0)!.toString(16)}}`}$`;
          wrong.push(...differing(source, flags, cases));
        }
      }
    expect(wrong.slice(0, 40)).toEqual([]);
  });
});
