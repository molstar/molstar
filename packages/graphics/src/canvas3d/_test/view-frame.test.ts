/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Viewport } from '../camera/util.js';
import { setViewFrame } from '../util.js';

// The `viewport` prop's frame in whole drawing buffer pixels at any pixel ratio (canvas.md §1).

describe("the canvas's view frame", () => {
  const buffer = { width: 1700, height: 1360 };

  it("rounds a static frame's CSS px times a fractional pixel ratio to whole pixels", () => {
    const frame = setViewFrame(
      Viewport(),
      { name: 'static-frame', params: { x: 11, y: 7, width: 333, height: 201 } },
      buffer,
      1.7,
    );
    expect(frame).toEqual(Viewport.create(19, 12, 566, 342));
    for (const v of [frame.x, frame.y, frame.width, frame.height]) expect(Number.isInteger(v)).toBe(true);
  });

  it('rounds a relative frame by its shares, and is the whole buffer for the canvas', () => {
    const params = { x: 0.25, y: 0.1, width: 0.333, height: 0.5 };
    expect(setViewFrame(Viewport(), { name: 'relative-frame', params }, buffer, 1.7)).toEqual(
      Viewport.create(425, 136, 566, 680),
    );
    expect(setViewFrame(Viewport(), { name: 'canvas' }, buffer, 1.7)).toEqual(Viewport.create(0, 0, 1700, 1360));
  });
});
