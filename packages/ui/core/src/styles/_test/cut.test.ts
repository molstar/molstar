/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { charactersOf, cutWords } from '../cut.js';

// Where a text may be cut (styles §10, Cut text), without a browser: `cutWords`'s marks read back. What a browser draws
// of them is `components/cut-text/_test/cut-text.browser.ts`.

/** What each cut would leave, shortest first: the text before each soft hyphen, the marks that draw nothing taken out. */
const cuts = (text: string, trails = false) => {
  const pieces = cutWords(text, trails).split('\u00ad');
  return pieces.slice(1).map((_, i) =>
    pieces
      .slice(0, i + 1)
      .join('')
      .replace(/[\u2060\u2061]/g, '')
      .replace(/\u00a0/g, ' '),
  );
};
/** The cuts after the first word. */
const words = (text: string) => cuts(text, true);

describe('cutWords', () => {
  it('after whole words, and inside the first', () => {
    expect(words('Hemoglobin subunit alpha')).toEqual(['Hemoglobin', 'Hemoglobin subunit']);
    expect(cuts('Body of it')).toEqual(['B', 'Bo', 'Bod', 'Body', 'Body of']);
    expect(cuts('Body')).toEqual(['B', 'Bo', 'Bod']);
    expect(words('Body')).toEqual([]);
    expect(cutWords('')).toBe('');
  });

  it('before the comma, the dash or the dot after a word, never after them', () => {
    expect(words('Alpha, beta: gamma')).toEqual(['Alpha', 'Alpha, beta']);
    expect(words('Chain A · 12–47 – end')).toEqual(['Chain', 'Chain A', 'Chain A · 12–47']);
    expect(cuts('a-b.cif')).toEqual(['a', 'a-b', 'a-b.c', 'a-b.ci']);
  });

  it('a number is not cut inside, one tied to its unit by a no-break space not from it', () => {
    expect(words('at 1,204.5 Å from HEM 201')).toEqual([
      'at',
      'at 1,204.5',
      'at 1,204.5 Å',
      'at 1,204.5 Å from',
      'at 1,204.5 Å from HEM',
    ]);
    expect(words('at 12\u00a0Å from')).toEqual(['at', 'at 12 Å']);
  });

  it('no line ends elsewhere: a hyphen, a slash, a bracket in a word is joined', () => {
    // after each of them a line could end without the mark
    expect(cutWords('x long-name/(b)', true)).toBe('x\u00ad\u00a0long-\u2060name/\u2060(\u2060b)\u2060');
    expect(cutWords('x a?b', true)).not.toMatch(/\?b/);
  });

  it('scripts without spaces, by their words', () => {
    expect(words('表示構造の解析')).toEqual(['表示', '表示構造', '表示構造の']);
    expect(cuts('表示構造').slice(0, 2)).toEqual(['表', '表示']);
    expect(words('โครงสร้างโปรตีน')).toEqual(['โครงสร้าง']);
  });

  it('never inside a character: marks, an emoji of several parts, a pair', () => {
    const family = '👩‍👩‍👧‍👦';
    expect(cuts(`${family}${family}`)).toEqual([family]);
    expect(cuts('e\u0301e\u0301')).toEqual(['e\u0301']);
    expect(charactersOf(`a${family}e\u0301`)).toEqual(['a', family, 'e\u0301']);
    // an emoji in a later word keeps its parts and its neighbours
    expect(words(`x ${family}${family} y`)).toEqual(['x', `x ${family}${family}`]);
    expect(cutWords(`x ${family}`, true)).toContain(family);
  });
});
