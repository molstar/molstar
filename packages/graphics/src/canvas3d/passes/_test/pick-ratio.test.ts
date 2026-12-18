/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { PickPass } from '../pick.js';

// A pick reads at the ratio its targets were sized at: a pixel ratio changed before the canvas resizes the targets is
// not read until they follow it, or a pick between read past them (interaction.md §1).

function graphics(pixelRatio: number) {
  const targets: { width: number; height: number }[] = [];
  const g = {
    pixelRatio,
    capabilities: { multipleRenderTargets: false },
    resources: {},
    createRenderTarget(width: number, height: number) {
      const t = {
        width,
        height,
        setSize(w: number, h: number) {
          t.width = w;
          t.height = h;
        },
        destroy() {},
        getByteCount: () => 0,
      };
      targets.push(t);
      return t;
    },
  };
  return { g, targets };
}

describe("the pick pass's ratio", () => {
  it('is the one its targets were sized at until they are sized again', () => {
    const { g, targets } = graphics(2);
    // a 350 × 213 CSS px frame at ratio 2, picked at half the CSS px
    const pass = new PickPass(g as unknown as GraphicsContext, 700, 426, 0.5);
    expect(targets[0]).toMatchObject({ width: 175, height: 107 });
    expect(pass.pickRatio).toBe(0.25);

    // the ratio changes; the canvas has not resized the pass yet: a pick of the old frame stays inside the targets
    g.pixelRatio = 1.7;
    expect(pass.pickRatio).toBe(0.25);
    expect(Math.floor(700 * pass.pickRatio)).toBeLessThanOrEqual(targets[0].width);
    expect(Math.floor(426 * pass.pickRatio)).toBeLessThanOrEqual(targets[0].height);

    // the resize: the frame at the new ratio, the ratio read with it
    pass.setSize(595, 362);
    expect(pass.pickRatio).toBeCloseTo(0.5 / 1.7, 12);
    expect(targets[0]).toMatchObject({ width: 175, height: 107 });
  });

  it('follows a pick scale set', () => {
    const { g } = graphics(2);
    const pass = new PickPass(g as unknown as GraphicsContext, 700, 426, 0.5);
    pass.setPickScale(1);
    expect(pass.pickRatio).toBe(0.5);
  });
});
