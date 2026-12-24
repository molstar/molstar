/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { centreOn, listRoom, placeWhenLaid } from '../place.js';

// A centred menu's place (commands §5.1): on the target's rect, in the scrim's coordinates; full width when narrow.

describe('centreOn', () => {
  const scrim = { left: 0, top: 0, width: 1200, height: 800 };

  it('centred on the stage, not on the scrim: a stage at the left of a wide shell', () => {
    const stage = { left: 0, top: 40, width: 900, height: 700 };
    expect(centreOn(scrim, stage, { narrowBelow: 560 })).toEqual({ left: 170, top: 124, width: 560 });
  });

  it('a stage offset in the scrim: its rect, in the scrim coordinates', () => {
    const at = { left: 100, top: 50, width: 1000, height: 700 };
    const stage = { left: 300, top: 50, width: 800, height: 500 };
    expect(centreOn(at, stage, { narrowBelow: 560 })).toEqual({ left: 320, top: 60, width: 560 });
  });

  it('narrow (below the stage’s threshold): the stage’s whole width, at its top', () => {
    const stage = { left: 0, top: 87, width: 400, height: 600 };
    expect(centreOn(scrim, stage, { narrowBelow: 560 })).toEqual({ left: 0, top: 87, width: 400 });
  });

  it('wide but under the menu and its gutters: the stage less its gutters', () => {
    const stage = { left: 0, top: 0, width: 580, height: 600 };
    expect(centreOn(scrim, stage, { narrowBelow: 560 })).toEqual({ left: 16, top: 72, width: 548 });
  });
});

describe('placeWhenLaid', () => {
  const scrim = { left: 0, top: 0, width: 712, height: 720 };
  const zero = { left: 0, top: 0, width: 0, height: 0 };

  it('a zero rect is never used; the first laid-out rect places it', () => {
    const rects = [zero, zero, { left: 0, top: 0, width: 712, height: 720 }];
    const applied: unknown[] = [];
    let frames = 0;
    placeWhenLaid(
      () => ({ scrim, target: rects.shift() ?? zero }),
      (box) => applied.push(box),
      (retry) => {
        frames++;
        retry();
      },
      { narrowBelow: 560 },
    );
    expect(frames).toBe(2);
    expect(applied).toEqual([{ left: 76, top: 86, width: 560 }]);
  });

  it('a stage narrower than its threshold: its whole width', () => {
    const applied: unknown[] = [];
    placeWhenLaid(
      () => ({ scrim, target: { left: 0, top: 0, width: 400, height: 720 } }),
      (box) => applied.push(box),
      () => {},
      { narrowBelow: 560 },
    );
    expect(applied).toEqual([{ left: 0, top: 0, width: 400 }]);
  });

  it('never laid out: it gives up, placing nothing', () => {
    const applied: unknown[] = [];
    placeWhenLaid(
      () => ({ scrim, target: zero }),
      (box) => applied.push(box),
      (retry) => retry(),
      {},
      3,
    );
    expect(applied).toEqual([]);
  });
});

describe('centreOn before layout', () => {
  it('a zero rect places nothing', () => {
    expect(centreOn({ left: 0, top: 0, width: 712, height: 720 }, { left: 0, top: 0, width: 0, height: 0 })).toBe(
      undefined,
    );
  });
});

describe('listRoom', () => {
  it('as many whole rows as fit beside the menu’s other parts, with the list’s padding', () => {
    // 480 less a head and a footer (70): 402 for rows of 24, 16 of them
    expect(listRoom(480, 70, 24, 8)).toBe(16 * 24 + 8);
    expect(listRoom(480, 88, 24, 8)).toBe(16 * 24 + 8);
    expect(listRoom(480, 89, 24, 8)).toBe(15 * 24 + 8);
  });
  it('three at least, however much else there is', () => {
    expect(listRoom(300, 290, 24, 8)).toBe(3 * 24 + 8);
  });
});
