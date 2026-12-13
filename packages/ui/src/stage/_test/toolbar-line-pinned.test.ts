/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { lineFit } from '../toolbar-line-model.js';

// A line of plain tools, option fields and view buttons, without priorities (stage §3.2, Items yield by priority: the
// defaults keep the line's order): its fit and its fields on the line at 13 widths, as the line drew them before items
// had priorities. Pinned: the defaults must lay it out the same.

const Widths = [360, 400, 480, 560, 640, 720, 799, 800, 900, 1000, 1100, 1280, 1600];
const line = (free: number, chip: number) => {
  const l = lineFit({
    free,
    compact: false,
    chip,
    tools: 4,
    options: [92, 100, 116, 104, 92],
    view: 3,
    viewMenuBelow: 800,
  });
  return [free, l.fit, l.shown];
};

describe('a line without priorities (pinned)', () => {
  it('tools, options and view: the options under their ⋯ first, the view one menu below 800 px', () => {
    expect(Widths.map((w) => line(w, 0))).toEqual([
      [360, 'view-menu', 0],
      [400, 'view-menu', 1],
      [480, 'view-menu', 2],
      [560, 'view-menu', 2],
      [640, 'view-menu', 3],
      [720, 'view-menu', 4],
      [799, 'view-menu', 5],
      [800, 'full', 5],
      [900, 'full', 5],
      [1000, 'full', 5],
      [1100, 'full', 5],
      [1280, 'full', 5],
      [1600, 'full', 5],
    ]);
  });

  it('with a chip that never yields: one menu where not even the ⋯ fits', () => {
    expect(Widths.map((w) => line(w, 120))).toEqual([
      [360, 'one-menu', 0],
      [400, 'view-menu', 0],
      [480, 'view-menu', 0],
      [560, 'view-menu', 1],
      [640, 'view-menu', 2],
      [720, 'view-menu', 3],
      [799, 'view-menu', 3],
      [800, 'full', 3],
      [900, 'full', 5],
      [1000, 'full', 5],
      [1100, 'full', 5],
      [1280, 'full', 5],
      [1600, 'full', 5],
    ]);
  });
});
