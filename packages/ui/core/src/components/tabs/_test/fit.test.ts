/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { overflowTabs, tabsFit } from '../fit.js';

// The overflow's fit (tabs §1, Overflow), fed widths: jsdom lays nothing out.

describe('overflowTabs', () => {
  const w = [60, 80, 70, 50, 90];

  it('sends none behind the menu while the line fits, the button no room then', () => {
    expect(overflowTabs(w, 350, 0, 28)).toEqual([false, false, false, false, false]);
    expect(overflowTabs(w, 349.6, 0, 28)).toEqual([false, false, false, false, false]);
  });

  it('keeps a run from the first while it fits beside the button, the rest behind it', () => {
    // 300 - 28 = 272: 60 (selected) + 80 + 70 = 210; 50 fits (260); 90 not
    expect(overflowTabs(w, 300, 0, 28)).toEqual([false, false, false, false, true]);
    // 200 - 28 = 172: 60 + 80 = 140; 70 not, nor any after it (the order kept: 50 would fit, but after a cut)
    expect(overflowTabs(w, 200, 0, 28)).toEqual([false, false, true, true, true]);
  });

  it('never sends the selected tab: its room is taken first, the run before it shortened', () => {
    // 200 - 28 - 90 (selected, last) = 82: 60 fits, 80 not
    expect(overflowTabs(w, 200, 4, 28)).toEqual([false, true, true, true, false]);
    // narrower than the selected tab and the button: only the selected stays
    expect(overflowTabs(w, 100, 2, 28)).toEqual([true, true, false, true, true]);
  });

  it('with none selected, every tab may go', () => {
    expect(overflowTabs(w, 80, -1, 28)).toEqual([true, true, true, true, true]);
    expect(overflowTabs([], 80, -1, 28)).toEqual([]);
  });
});

describe('tabsFit', () => {
  it('is whether the line of tabs fits the width, a rounding aside', () => {
    expect(tabsFit([100, 100], 200)).toBe(true);
    expect(tabsFit([100, 100.4], 200)).toBe(true);
    expect(tabsFit([100, 101], 200)).toBe(false);
  });
});
