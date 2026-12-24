/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { compareFits, fitOf, matchPositions, rankBy } from '../match.js';

describe('how well a search fits (text §1)', () => {
  it('ranks a whole word, then a word’s start, then letters together, then scattered ones', () => {
    const map = ['Move all parts', 'Remap the colors', 'Mapping', 'Show the density of the map'];
    // the scattered one is not shown beside better ones
    expect(rankBy(map, 'map', (t) => t)).toEqual([...map.slice(1)].reverse());
    expect(rankBy(map, ' ', (t) => t)).toEqual(map);
  });

  it('marks the letters it ranked by, and finds what it found', () => {
    expect(matchPositions('Set the settle time', 'settle')).toEqual([8, 9, 10, 11, 12, 13]);
    expect(matchPositions('Color by chain', 'color ch')).toEqual([0, 1, 2, 3, 4, 9, 10]);
    expect(matchPositions('Fetch map', 'fetch map')).toEqual([0, 1, 2, 3, 4, 5, 6, 7, 8]);
    expect(matchPositions('Move all parts', 'map')).toEqual([0, 5, 9]);
    expect(matchPositions('Move', 'map')).toEqual([]);
    expect(fitOf('Move', 'map')).toBeUndefined();
    expect(fitOf('Move', '')).toEqual({ tier: 0, score: 0 });
  });

  it('a score orders within a tier only, whatever it is: a long text of one tier never falls to the next', () => {
    const long = 'x'.repeat(5000);
    // many letters side by side, but inside a word: under one whole letter
    const inside = fitOf(`q${'ab'.repeat(400)}`, 'ab'.repeat(400))!;
    const whole = fitOf(`${long} a`, 'a')!;
    expect(inside.score).toBeGreaterThan(1000);
    expect(compareFits(whole, inside)).toBeLessThan(0);
    // equal fits are equal, however long the text: the order given stays; only the text itself is lifted
    expect(compareFits(fitOf('Map', 'map')!, fitOf(`Map ${long}`, 'map')!)).toBe(0);
    expect(rankBy([`Map ${long}`, 'Map of it', 'Map…'], 'map', (t) => t)).toEqual(['Map…', `Map ${long}`, 'Map of it']);
  });

  it('scattered letters are found only when nothing fits better', () => {
    expect(rankBy(['Clear the connection', 'Cartoon', 'A supercartoon'], 'cartoon', (t) => t)).toEqual([
      'Cartoon',
      'A supercartoon',
    ]);
    expect(rankBy(['Clear the connection', 'Undo'], 'cartoon', (t) => t)).toEqual(['Clear the connection']);
  });
});
