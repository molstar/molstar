/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { segmentedFits } from '../fits.js';

const named = (...labels: string[]) => labels.map((label) => ({ label }));

describe('segmentedFits (styles §5, when a strip fits)', () => {
  it('takes two to four one-word names, their count times the longest 32 characters at most', () => {
    expect(segmentedFits(named('Tracks', 'Text'))).toBe(true);
    expect(segmentedFits(named('PAE', 'Ramachandran'))).toBe(true);
    expect(segmentedFits(named('X', 'Y', 'Z'))).toBe(true);
    expect(segmentedFits(named('Distance', 'Angle', 'Dihedral', 'Label'))).toBe(true);
  });

  it('refuses one option, five names, a line too long or a name of two words', () => {
    expect(segmentedFits(named('Image'))).toBe(false);
    expect(segmentedFits(named('A', 'B', 'C', 'D', 'E'))).toBe(false);
    // Selection's kinds: "Transparency" left "Material" alone on a second line
    expect(segmentedFits(named('Color', 'Transparency', 'Glow', 'Material'))).toBe(false);
    expect(segmentedFits(named('Plain', 'Residue classes', 'Hydrophobicity'))).toBe(false);
  });

  it('takes up to six icons, whatever their names', () => {
    expect(segmentedFits(named('Cartoon', 'Ball & stick', 'Spacefill', 'Surface'), true)).toBe(true);
    expect(segmentedFits(named('1', '2', '3', '4', '5', '6'), true)).toBe(true);
    expect(segmentedFits(named('1', '2', '3', '4', '5', '6', '7'), true)).toBe(false);
  });
});
