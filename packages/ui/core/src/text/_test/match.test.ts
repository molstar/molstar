/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fuzzyScore, matchPositions, rankBy } from '../match.js';

describe('how well a search fits (text §1)', () => {
  it('ranks a whole word, then a word’s start, then letters together, then scattered ones', () => {
    const map = ['Move all parts', 'Remap the colors', 'Mapping', 'Show the density of the map'];
    expect(rankBy(map, 'map', (t) => t)).toEqual([...map].reverse());
    expect(rankBy(map, ' ', (t) => t)).toEqual(map);
  });

  it('marks the letters it ranked by, and finds what it found', () => {
    expect(matchPositions('Set the settle time', 'settle')).toEqual([8, 9, 10, 11, 12, 13]);
    expect(matchPositions('Color by chain', 'color ch')).toEqual([0, 1, 2, 3, 4, 9, 10]);
    expect(matchPositions('Fetch map', 'fetch map')).toEqual([0, 1, 2, 3, 4, 5, 6, 7, 8]);
    expect(matchPositions('Move all parts', 'map')).toEqual([0, 5, 9]);
    expect(matchPositions('Move', 'map')).toEqual([]);
    expect(fuzzyScore('Move', 'map')).toBeUndefined();
    expect(fuzzyScore('Move', '')).toBe(0);
  });
});
