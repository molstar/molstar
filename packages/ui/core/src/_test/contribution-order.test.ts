/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { type Contributed, ordered, overridden } from '../contribution-order.js';

// Ordered contributions (shell §2, Keeping the layout and its contributions): an id list with a rest marker, overrides.

const entries = [
  { id: 'a', title: 'A' },
  { id: 'b', title: 'B' },
  { id: 'c', title: 'C' },
  { id: 'd', title: 'D' },
];
const entriesOf = <T>(r: Contributed<T>) => (r.refused === undefined ? r.entries : undefined);
const ids = (r: Contributed<{ id: string }>) => entriesOf(r)?.map((e) => e.id);

describe('ordered', () => {
  it('puts the listed ids first, in the list, the rest at the marker in their own order', () => {
    expect(ids(ordered(entries, ['c', '...', 'a'], { rest: '...' }))).toEqual(['c', 'b', 'd', 'a']);
    expect(ids(ordered(entries, ['...', 'b']))).toEqual(['a', 'c', 'd', 'b']);
    expect(ids(ordered(entries, ['d', 'b', '...']))).toEqual(['d', 'b', 'a', 'c']);
  });

  it('puts the unlisted last when the list has no marker, and returns the entries for an empty list', () => {
    expect(ids(ordered(entries, ['c']))).toEqual(['c', 'a', 'b', 'd']);
    expect(ids(ordered(entries, []))).toEqual(['a', 'b', 'c', 'd']);
  });

  it('takes another marker', () => {
    expect(ids(ordered(entries, ['d', '*'], { rest: '*' }))).toEqual(['d', 'a', 'b', 'c']);
  });

  it('refuses an unknown id, a second marker and an id listed twice, with a reason', () => {
    expect(ordered(entries, ['x', '...'])).toEqual({ refused: expect.stringContaining('x') });
    expect(ordered(entries, ['...', 'a', '...'])).toEqual({ refused: expect.stringContaining('...') });
    expect(ordered(entries, ['a', 'b', 'a'])).toEqual({ refused: expect.stringContaining('a') });
  });

  it('does not change the entries it is given', () => {
    const before = [...entries];
    ordered(entries, ['d', '...']);
    expect(entries).toEqual(before);
  });
});

describe('overridden', () => {
  it('removes an entry for null, patches one keeping its id, leaves the rest', () => {
    const r = overridden(entries, { b: null, c: { title: 'Changed', id: 'z' } });
    expect(entriesOf(r)).toEqual([
      { id: 'a', title: 'A' },
      { id: 'c', title: 'Changed' },
      { id: 'd', title: 'D' },
    ]);
  });

  it('ignores an override of an id that is not there (it may register later)', () => {
    expect(entriesOf(overridden(entries, { nope: null, later: { title: 'X' } }))).toEqual(entries);
  });

  it('returns the same entries for no overrides', () => {
    expect(entriesOf(overridden(entries, {}))).toEqual(entries);
  });
});
