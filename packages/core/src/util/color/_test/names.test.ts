/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { colorWords } from '../names.js';

describe('a color in words', () => {
  it('its name when it has one, else its hex', () => {
    expect(colorWords(0xffffff)).toBe('white');
    expect(colorWords(0x000000)).toBe('black');
    expect(colorWords(0x0000ab)).toBe('#0000ab');
    // two names of one color: the first
    expect(colorWords(0x808080)).toBe('gray');
  });
});
