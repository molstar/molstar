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
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ComputeRenderable } from '../../../gl/renderable.js';
import type { Values } from '../../../gl/renderable/schema.js';
import type { DefineValues } from '../../../gl/shader-code.js';
import { preprocessShader } from '../../../gl/shader-preprocessor.js';
import { getWgslDefineLookup, getWgslDefines } from '../../../gl/webgpu/program.js';
import { MarkingParams, MarkingPass, type OverlaySchema } from '../marking.js';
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

type OverlayRenderable = ComputeRenderable<Values<typeof OverlaySchema>>;

/** the occluder edge's steps (`MarkingParams.occluderEdges`), as both shaders write them */
const OccluderSteps = [
  // the hidden share recovered from the coverage
  '(m.g - m.r) / max(1.0 - m.r, 0.001) - 0.25) * 2.0',
  'abs(h.x - h.y) * min(c.x, c.y)',
  'abs(h.z - h.w) * min(c.z, c.w)',
  'if (occ > edge)',
  'max(center.r, hiddenAt(center))',
];
/** the closing's steps (`MarkingParams.closeGaps`): marked coverage within two steps on both sides, half covered counts */
const CloseSteps = [
  'coverageAt(coords - 2.0 * d)',
  'coverageAt(coords + 2.0 * d)',
  '2.0 * min(before, after)',
  'max(bridged(coords, d.xy), bridged(coords, d.zw))',
  'closedAt(coords + offset.xy, c.x, offset)',
  'closedAt(coords - offset.yw, c.w, offset)',
  'edge = max(abs(closed.x - closed.y), abs(closed.z - closed.w))',
];
/** the edge as before the options: the raw coverage's difference */
const PlainEdge = 'edge = max(abs(m1.r - m2.r), abs(m3.r - m4.r))';

function expectSteps(code: string, occluder: boolean, close: boolean, at: string) {
  for (const step of OccluderSteps) {
    if (occluder) expect(code, `${at}: ${step}`).toContain(step);
    else expect(code, `${at}: ${step}`).not.toContain(step);
  }
  for (const step of CloseSteps) {
    if (close) expect(code, `${at}: ${step}`).toContain(step);
    else expect(code, `${at}: ${step}`).not.toContain(step);
  }
  if (occluder || close) expect(code, at).not.toContain(PlainEdge);
  else expect(code, at).toContain(PlainEdge);
}

const Options = [
  [false, false],
  [true, false],
  [false, true],
  [true, true],
] as const;

describe('the marking overlay shaders', () => {
  it('have both edge options off by default', () => {
    const defaults = PD.getDefaultValues(MarkingParams);
    expect(defaults.occluderEdges).toBe(false);
    expect(defaults.closeGaps).toBe(false);
  });

  it('compile the edge rule on WebGPU by its defines only', () => {
    for (const [occluder, close] of Options) {
      const values: DefineValues = {
        dMarkingShading: ValueCell.create('off'),
        dMarkingOccluderEdges: ValueCell.create(occluder),
        dMarkingCloseGaps: ValueCell.create(close),
      };
      const defines = getWgslDefines(values);
      const code = preprocessShader(overlay_wgsl(getWgslDefineLookup(defines)), defines);
      expectSteps(code, occluder, close, `wgsl ${occluder} ${close}`);
    }
  });

  // the fragment sources the WebGL context compiles for the overlay, its conditionals resolved with its defines
  it('compile the edge rule on WebGL by its defines only, the program rebuilt when they change', () => {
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
      const overlaySources = () => sources.filter((s) => s.includes('vec4 getEdge('));
      expect(overlaySources().length).toBe(1);
      expectSteps(overlaySources()[0], false, false, 'glsl, the defaults');
      const overlay = (pass as unknown as { overlay: OverlayRenderable }).overlay;
      for (const [occluder, close] of Options.slice(1)) {
        ValueCell.update(overlay.values.dMarkingOccluderEdges, occluder);
        ValueCell.update(overlay.values.dMarkingCloseGaps, close);
        overlay.update();
        const all = overlaySources();
        expectSteps(all[all.length - 1], occluder, close, `glsl ${occluder} ${close}`);
      }
    } finally {
      pass.destroy();
      ctx.destroy();
    }
  });

  it('write the same steps in GLSL and WGSL', () => {
    const wgsl = overlay_wgsl(() => false);
    for (const step of [...OccluderSteps, ...CloseSteps, PlainEdge]) {
      expect(wgsl, step).toContain(step);
      expect(overlay_frag, step).toContain(step);
    }
  });
});
