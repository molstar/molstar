/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createGl } from '../../../gl/_test/gl.shim.js';
import { createContext } from '../../../gl/webgl/context.js';
import { overlay_frag } from '../../../gl/webgl/shader/marking/overlay.frag.js';
import { overlay_wgsl } from '../../../gl/webgpu/shader/marking.wgsl.js';
import { MarkingPass } from '../marking.js';
import { PassTargets } from '../pass-targets.js';

// The marking overlay's edge rule (graphics spec, marking.md §2) evaluated on the CPU over a small mask, as the
// overlay's `getEdge` reads it, and the steps it rests on found in both shaders' sources

/** a mask texel: `r` 0 where marked (1 unmarked), `g` the hidden flag of a marked texel (opacity 1) */
type Texel = { r: number; g: number };
type Mask = { width: number; height: number; at: (x: number, y: number) => Texel };

/** a mask from rows of characters: '.' unmarked, 'v' marked and visible, 'h' marked and hidden */
function maskOf(rows: string[]): Mask {
  const height = rows.length;
  const width = rows[0].length;
  return {
    width,
    height,
    at: (x, y) => {
      // clamped at the border, as the overlay's reads
      const c = rows[Math.min(height - 1, Math.max(0, y))][Math.min(width - 1, Math.max(0, x))];
      return c === '.' ? { r: 1, g: 1 } : { r: 0, g: c === 'h' ? 1 : 0 };
    },
  };
}

type Rule = { close: boolean; occluder: boolean };
const Built: Rule = { close: true, occluder: true };

/** the overlay's edge alpha at (`x`, `y`), samples `s` texels apart (`uEdgeScale`), fog none */
function edgeAt(mask: Mask, x: number, y: number, s: number, rule: Rule = Built) {
  const coverageAt = (x: number, y: number) => 1 - mask.at(x, y).r;
  const hiddenAt = (t: Texel) => Math.min(1, Math.max(0, ((t.g - t.r) / Math.max(1 - t.r, 0.001) - 0.25) * 2));
  const bridged = (x: number, y: number, dx: number, dy: number) => {
    const before = Math.max(coverageAt(x - dx, y - dy), coverageAt(x - 2 * dx, y - 2 * dy));
    const after = Math.max(coverageAt(x + dx, y + dy), coverageAt(x + 2 * dx, y + 2 * dy));
    return Math.min(1, Math.max(0, 2 * Math.min(before, after)));
  };
  const closedAt = (x: number, y: number, c: number) => Math.max(c, bridged(x, y, s, 0), bridged(x, y, 0, s));

  const samples = [
    [x + s, y],
    [x - s, y],
    [x, y + s],
    [x, y - s],
  ] as const;
  const c = samples.map(([sx, sy]) => coverageAt(sx, sy));
  let edge = Math.max(Math.abs(c[0] - c[1]), Math.abs(c[2] - c[3]));
  if (edge > 0 && rule.close) {
    const closed = samples.map(([sx, sy], i) => closedAt(sx, sy, c[i]));
    edge = Math.max(Math.abs(closed[0] - closed[1]), Math.abs(closed[2] - closed[3]));
  }
  if (!rule.occluder) return edge;
  const h = samples.map(([sx, sy]) => hiddenAt(mask.at(sx, sy)));
  const occ = Math.max(Math.abs(h[0] - h[1]) * Math.min(c[0], c[1]), Math.abs(h[2] - h[3]) * Math.min(c[2], c[3]));
  return Math.max(edge, occ);
}

/** the largest edge alpha over the texels of `mask` in columns `x0` to `x1` */
function maxEdge(mask: Mask, x0: number, x1: number, s: number, rule?: Rule) {
  let max = 0;
  for (let y = 0; y < mask.height; ++y) for (let x = x0; x <= x1; ++x) max = Math.max(max, edgeAt(mask, x, y, s, rule));
  return max;
}

describe('the marking edge rule', () => {
  // two marked blocks a texel apart: the closing covers the gap, no edge between them; without it, two edges
  const narrow = maskOf(Array.from({ length: 7 }, () => 'vvvvvvvv.vvvvvvvv'));
  it('draws no edge across a gap narrower than the edge', () => {
    expect(maxEdge(narrow, 4, 12, 1)).toBe(0);
    expect(maxEdge(narrow, 4, 12, 1, { close: false, occluder: true })).toBe(1);
  });

  it('keeps an edge on each side of a wider gap', () => {
    const wide = maskOf(Array.from({ length: 7 }, () => 'vvvvvvvv......vvvvvvvv'));
    expect(edgeAt(wide, 7, 3, 1)).toBe(1);
    expect(edgeAt(wide, 14, 3, 1)).toBe(1);
    expect(edgeAt(wide, 11, 3, 1)).toBe(0);
  });

  // a mark whose left half an unmarked occluder hides: an edge where it crosses; without the occluder edge, none
  const crossed = maskOf(Array.from({ length: 7 }, () => 'hhhhhhhhvvvvvvvv'));
  it('draws an edge where an unmarked occluder crosses a mark, none without the depth test', () => {
    expect(edgeAt(crossed, 7, 3, 1)).toBe(1);
    expect(edgeAt(crossed, 8, 3, 1)).toBe(1);
    expect(edgeAt(crossed, 3, 3, 1)).toBe(0);
    expect(edgeAt(crossed, 7, 3, 1, { close: true, occluder: false })).toBe(0);
    // without the depth test every marked texel reads hidden
    const allHidden = maskOf(Array.from({ length: 7 }, () => 'hhhhhhhhhhhhhhhh'));
    expect(maxEdge(allHidden, 2, 13, 1)).toBe(0);
  });
});

/** the edge rule's steps, as both shaders write them */
const Steps = [
  // the hidden share recovered from the coverage
  '(m.g - m.r) / max(1.0 - m.r, 0.001) - 0.25) * 2.0',
  // the closing: marked coverage within two steps on both sides, half covered counts
  'coverageAt(coords - 2.0 * d)',
  'coverageAt(coords + 2.0 * d)',
  '2.0 * min(before, after)',
  'max(bridged(coords, d.xy), bridged(coords, d.zw))',
  'closedAt(coords + offset.xy, c.x, offset)',
  'closedAt(coords - offset.yw, c.w, offset)',
  'edge = max(abs(closed.x - closed.y), abs(closed.z - closed.w))',
  // the occluder edge
  'abs(h.x - h.y) * min(c.x, c.y)',
  'abs(h.z - h.w) * min(c.z, c.w)',
  'if (occ > edge)',
  'max(center.r, hiddenAt(center))',
];

describe('the marking overlay shaders', () => {
  it('carry the edge rule on WebGPU and WebGL alike', () => {
    const wgsl = overlay_wgsl(() => false);
    for (const step of Steps) {
      expect(wgsl, step).toContain(step);
      expect(overlay_frag, step).toContain(step);
    }
  });

  // the fragment source the WebGL context compiles for the overlay, assembled with its defines and chunks
  it('compiles the overlay with the edge rule on WebGL', () => {
    const gl = createGl(64, 64, { preserveDrawingBuffer: true });
    const sources: string[] = [];
    const shaderSource = gl.shaderSource;
    gl.shaderSource = (shader: WebGLShader, source: string) => {
      sources.push(source);
      shaderSource.call(gl, shader, source);
    };
    const ctx = createContext(gl);
    const pass = new MarkingPass(new PassTargets(ctx), 64, 64, ctx.resources.renderbuffer('depth16', 'depth', 64, 64));
    try {
      const overlay = sources.filter((s) => s.includes('vec4 getEdge('));
      expect(overlay.length).toBeGreaterThan(0);
      for (const step of Steps) expect(overlay[0], step).toContain(step);
    } finally {
      pass.destroy();
      ctx.destroy();
    }
  });
});
