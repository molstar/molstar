/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { drawLegends, type ImageLegend, legendLayout } from '../legend-overlay.js';

// The Legend overlay drawn into exported pixels (plugin › Canvas › Image, Overlays), headless: the colors only (no
// OffscreenCanvas in Node, so no words).

const W = 400;
const H = 400;
const pixel = (px: Uint8Array, x: number, y: number) => {
  const o = (y * W + x) * 4;
  return (px[o] << 16) | (px[o + 1] << 8) | px[o + 2];
};
const gradient: ImageLegend = {
  label: 'B-factor',
  legend: {
    kind: 'gradient',
    items: [
      { label: '0', color: 0x0000ff },
      { label: '100', color: 0xff0000 },
    ],
  },
};
const categorical: ImageLegend = {
  label: 'Chain',
  legend: { kind: 'categorical', items: [{ label: 'A', color: 0x00ff00 }] },
};

describe('the Legend overlay', () => {
  it('a gradient is a ramp from its first color to its last, its end labels under it; mirrored right to left', () => {
    const { rows, panel, pad, unit } = legendLayout(W, H, [gradient]);
    expect(rows.map((r) => r.kind)).toEqual(['title', 'ramp', 'ends']);
    expect(rows[2]).toMatchObject({ text: '0', end: '100' });
    const px = drawLegends(new Uint8Array(W * H * 4), W, H, [gradient], false);
    const y = panel.y + rows[1].y + Math.floor(unit / 2);
    expect(pixel(px, panel.x + pad, y)).toBe(0x0000ff);
    expect(pixel(px, panel.x + panel.w - pad - 1, y)).toBe(0xff0000);
    const mirrored = drawLegends(new Uint8Array(W * H * 4), W, H, [gradient], true);
    const left = legendLayout(W, H, [gradient], true).panel;
    expect(pixel(mirrored, left.x + pad, y)).toBe(0xff0000);
    expect(pixel(mirrored, left.x + left.w - pad - 1, y)).toBe(0x0000ff);
  });

  it('right to left: the panel in the top-left corner, a swatch at the start of its row (the right)', () => {
    const ltr = legendLayout(W, H, [categorical]);
    const rtl = legendLayout(W, H, [categorical], true);
    expect(ltr.panel.x + ltr.panel.w).toBeGreaterThan(W - ltr.unit);
    expect(rtl.panel.x).toBeLessThan(rtl.unit);
    const px = drawLegends(new Uint8Array(W * H * 4), W, H, [categorical], true);
    const y = rtl.panel.y + rtl.rows[1].y + Math.floor(rtl.unit / 2);
    expect(pixel(px, rtl.panel.x + rtl.panel.w - rtl.pad - 1, y)).toBe(0x00ff00);
    expect(pixel(px, rtl.panel.x + rtl.pad, y)).not.toBe(0x00ff00);
  });
});
