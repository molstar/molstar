/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { argumentWords } from '../../../packages/core/src/util/commands-in-words.ts';
import { argumentsOf, formatsOf, levelsOf } from '../../view-reference.mjs';

const sizes = ['s', 'm'].map((value) => ({ value }));
/** A command that takes `size`, and `depth` with the size `m`. */
const catalogue = [
  {
    id: 'a.b',
    arguments: [
      { name: 'size', options: sizes },
      { name: 'frame', optional: true, description: 'Counted from 0' },
    ],
  },
];
const plugin = {
  commands: {
    context: {},
    get: () => ({ params: (_, v) => (v.size === 'm' ? { size: {}, depth: {} } : { size: {} }) }),
  },
};
const row =
  (...names) =>
  () => ({ list: new Map(names.map((n) => [n, ''])) });

describe('the arguments in the reference', () => {
  it('are what the command takes, one of a few said, and what it takes with one choice only', () => {
    expect(argumentsOf(plugin, catalogue, row('size', 'frame', 'depth'), argumentWords).of('a.b')).toBe(
      " `{ size: 's' | 'm', frame?: number from 0, depth? (with size: 'm') }`",
    );
  });

  it('agree with their types, both ways', () => {
    expect(() => argumentsOf(plugin, catalogue, row('size', 'frame', 'signal'), argumentWords)).toThrow(
      /its type has signal, which it refuses/,
    );
    expect(() => argumentsOf(plugin, catalogue, row('size'), argumentWords)).toThrow(
      /takes frame, which its type has not/,
    );
  });

  it('a long list is said once, by its name', () => {
    const themes = [...'abcdefgh'].map((value) => ({ value }));
    const { of, lists } = argumentsOf(
      plugin,
      [{ id: 'a.b', arguments: [{ name: 'format', options: themes }] }],
      () => undefined,
      argumentWords,
    );
    expect(of('a.b')).toBe(' `{ format: Formats }`');
    expect(lists.get('Formats')).toEqual([...'abcdefgh']);
  });

  it('a format is told with the feature that reads it, a level with what it is of', () => {
    const rows = [{ name: 'Trajectory', formats: 'xyz sdf' }];
    expect(formatsOf(['pdb'], ['pdb', 'xyz', 'sdf', 'odd'], ['auto', 'pdb', 'zip'], rows)).toBe(
      '`pdb`, or `auto`; with `Trajectory` also `xyz`, `sdf`; with `DefaultStructPluginSpec` also `odd`; `zip` of `data.load-url` alone',
    );
    expect(levelsOf(['residue', 'cell'], { volume: ['cell'] })).toBe('of atoms `residue`; of a volume `cell`');
  });
});
