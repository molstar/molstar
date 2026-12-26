/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { nearest } from '../nearest.js';

it('the nearest name, at most a third of it changed', () => {
  expect(nearest('representation.colour', ['representation.add', 'representation.color'])).toBe('representation.color');
  expect(nearest('lable', ['view', 'label'])).toBe('label');
  expect(nearest('gone', ['undo.last', 'throws'])).toBeUndefined();
  expect(nearest('q', ['p'])).toBeUndefined();
  // two neighbours swapped are one change
  expect(nearest('ebx', ['bex'])).toBe('bex');
  expect(nearest('chian', ['chan', 'chain'])).toBe('chan');
  expect(nearest('p54', ['p53', 'egfr'])).toBe('p53');
});
