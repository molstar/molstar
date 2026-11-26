// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { isStacked, StackBelowPx } from '../src/_stories/support/real-stage.js';

// The stories' stage at phone width: the panel stacks under the canvas below 600 px (the panel's 360 px took ~95 % of a
// phone's row, the structure a sliver). The rule is `isStacked`; the layout follows it in `RealStage`.

describe('the stage stacks its panel under the canvas', () => {
  it('below the width, and only there', () => {
    expect(StackBelowPx).toBe(600);
    expect(isStacked(375, StackBelowPx)).toBe(true);
    expect(isStacked(599, StackBelowPx)).toBe(true);
    expect(isStacked(600, StackBelowPx)).toBe(false);
    expect(isStacked(1280, StackBelowPx)).toBe(false);
  });

  it('never without a width to stack at, nor before the frame is measured', () => {
    expect(isStacked(375, undefined)).toBe(false);
    expect(isStacked(0, StackBelowPx)).toBe(false);
  });
});
