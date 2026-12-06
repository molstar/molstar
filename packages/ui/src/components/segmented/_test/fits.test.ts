/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SegmentedCharPx, SegmentedIconPx, SegmentedPadPx, segmentedFits, textWidth } from '../fits.js';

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

  it('takes up to six icons, whatever their names; the flag alone (options without icons) is names', () => {
    const icons = (...labels: string[]) => labels.map((label) => ({ label, icon: 'shapes' }));
    expect(segmentedFits(icons('Cartoon', 'Ball & stick', 'Spacefill', 'Surface'), true)).toBe(true);
    expect(segmentedFits(icons('1', '2', '3', '4', '5', '6'), true)).toBe(true);
    expect(segmentedFits(icons('1', '2', '3', '4', '5', '6', '7'), true)).toBe(false);
    expect(segmentedFits(named('Cartoon', 'Ball & stick', 'Spacefill', 'Surface'), true)).toBe(false);
  });

  it('counts what a line draws: a grapheme one, a wide character (CJK, fullwidth, emoji) two', () => {
    expect(textWidth('Text')).toBe(4);
    expect(textWidth('表示')).toBe(4);
    expect(textWidth('ＡＢ')).toBe(4);
    expect(textWidth('🧬')).toBe(2);
    expect(textWidth('👩‍🔬')).toBe(2);
    expect(textWidth('é')).toBe(1);
    // four CJK names of five characters draw 40: no strip; four of four draw 32: a strip
    expect(segmentedFits(named('分子表示法', '原子', '残基', '鎖'))).toBe(false);
    expect(segmentedFits(named('分子表示', '原子', '残基', '鎖'))).toBe(true);
    // four joined emoji draw 8 (20 UTF-16 units): two such names fit
    expect(segmentedFits(named('👩‍🔬👩‍🔬👩‍🔬👩‍🔬', 'A'))).toBe(true);
  });
});

describe('segmentedFits with the container’s width', () => {
  it('names: the line of equal segments (the widest name, seven pixels a character and a side pad) must fit it', () => {
    const line = (n: number, widest: number) => n * (widest * SegmentedCharPx + SegmentedPadPx);
    const options = named('Tracks', 'Text');
    expect(segmentedFits(options, false, line(2, 6))).toBe(true);
    expect(segmentedFits(options, false, line(2, 6) - 1)).toBe(false);
    // the names alone decide while the width is not known
    expect(segmentedFits(options)).toBe(true);
    // a width never makes a strip of what the names refuse
    expect(segmentedFits(named('Color', 'Transparency', 'Glow', 'Material'), false, 10_000)).toBe(false);
  });

  it('icons: a square each', () => {
    const icons = ['1', '2', '3', '4'].map((label) => ({ label, icon: 'shapes' }));
    expect(segmentedFits(icons, true, 4 * SegmentedIconPx)).toBe(true);
    expect(segmentedFits(icons, true, 4 * SegmentedIconPx - 1)).toBe(false);
  });
});
