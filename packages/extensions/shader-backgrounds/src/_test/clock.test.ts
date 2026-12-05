/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { BackgroundClocks } from '../clock.js';

describe("the shader background's clock", () => {
  it('counts from the first frame on a context, at each view its own speed', () => {
    const clocks = new BackgroundClocks();
    const graphics = {};
    const a = {};
    const b = {};
    // the views' clocks are absolute: the time from the first frame on the context
    expect(clocks.viewTime(graphics, a, 10_000, 1)).toBe(0);
    expect(clocks.viewTime(graphics, b, 10_000, 2)).toBe(0);
    // two canvases on one context drawing in turn: each its speed, not a mix
    for (let t = 10_100; t <= 12_000; t += 100) {
      expect(clocks.viewTime(graphics, a, t, 1)).toBeCloseTo((t - 10_000) / 1000, 9);
      expect(clocks.viewTime(graphics, b, t, 2)).toBeCloseTo(((t - 10_000) / 1000) * 2, 9);
    }
    // an image pass: the last view frame's
    expect(clocks.imageTime(graphics)).toBeCloseTo(4, 9);
    // a view joining later at the same speed shows the time of the others
    expect(clocks.viewTime(graphics, {}, 12_000, 1)).toBeCloseTo(2, 9);
  });

  it('goes on from the time reached where the speed changes', () => {
    const clocks = new BackgroundClocks();
    const graphics = {};
    const view = {};
    clocks.viewTime(graphics, view, 0, 1);
    expect(clocks.viewTime(graphics, view, 2000, 1)).toBeCloseTo(2, 9);
    // the frame of the change: the time until it at the old speed, the new one from it on
    expect(clocks.viewTime(graphics, view, 3000, 3)).toBeCloseTo(3, 9);
    expect(clocks.viewTime(graphics, view, 4000, 0)).toBeCloseTo(6, 9);
    expect(clocks.viewTime(graphics, view, 9000, 0)).toBeCloseTo(6, 9);
  });

  it('resumes from speed 0 where it stopped, with no frames drawn while stopped', () => {
    const clocks = new BackgroundClocks();
    const graphics = {};
    const view = {};
    clocks.viewTime(graphics, view, 0, 1);
    expect(clocks.viewTime(graphics, view, 10_000, 1)).toBeCloseTo(10, 9);
    // speed 0: one frame, then none for a minute (a view at speed 0 asks for none)
    expect(clocks.viewTime(graphics, view, 10_000, 0)).toBeCloseTo(10, 9);
    expect(clocks.viewTime(graphics, view, 70_000, 2)).toBeCloseTo(10, 9);
    expect(clocks.viewTime(graphics, view, 71_000, 2)).toBeCloseTo(12, 9);
  });

  it("an image pass's frames with a time of their own count from the first frame's, not the canvas's since", () => {
    const clocks = new BackgroundClocks();
    const graphics = {};
    const view = {};
    clocks.viewTime(graphics, view, 0, 1);
    clocks.viewTime(graphics, view, 4000, 1);
    expect(clocks.imageTime(graphics, 0)).toBeCloseTo(4, 9);
    // the canvas draws on meanwhile
    clocks.viewTime(graphics, view, 9000, 1);
    expect(clocks.imageTime(graphics, 0.5)).toBeCloseTo(4.5, 9);
    expect(clocks.imageTime(graphics)).toBeCloseTo(9, 9);
  });

  it('starts at 0 on another context, an image before any view frame too', () => {
    const clocks = new BackgroundClocks();
    const view = {};
    clocks.viewTime({}, view, 0, 1);
    clocks.viewTime({}, view, 5000, 1);
    const other = {};
    expect(clocks.imageTime(other)).toBe(0);
    expect(clocks.viewTime(other, view, 9000, 1)).toBe(0);
  });
});
