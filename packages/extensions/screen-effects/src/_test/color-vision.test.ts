/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  type ColorVisionDeficiency,
  ColorVisionEffect,
  ColorVisionParams,
  ColorVisionPresets,
  getColorVisionMatrix,
  MachadoMatrices,
} from '../index.js';

const Deficiencies: ColorVisionDeficiency[] = ['protan', 'deutan', 'tritan', 'achromatopsia'];

/** the matrix applied to (r, g, b), as the shader does (column-major) */
function apply(m: Mat3, rgb: [number, number, number]) {
  return [0, 1, 2].map((row) => m[row] * rgb[0] + m[3 + row] * rgb[1] + m[6 + row] * rgb[2]);
}

/** `m` (column-major) row-major, as the tables are */
const rowMajor = (m: Mat3) => [0, 1, 2].flatMap((row) => [m[row], m[3 + row], m[6 + row]]);

describe('the colour vision simulation', () => {
  it("takes Machado's matrices at the tabulated severities, linear between them", () => {
    for (const d of ['protan', 'deutan', 'tritan'] as const) {
      const table = MachadoMatrices[d];
      expect(table.length).toBe(11);
      for (let i = 0; i <= 10; ++i) {
        const m = rowMajor(getColorVisionMatrix(Mat3(), d, i / 10));
        for (let k = 0; k < 9; ++k) expect(m[k], `${d} ${i / 10} ${k}`).toBeCloseTo(table[i][k], 6);
      }
      const half = rowMajor(getColorVisionMatrix(Mat3(), d, 0.55));
      for (let k = 0; k < 9; ++k) expect(half[k]).toBeCloseTo((table[5][k] + table[6][k]) / 2, 6);
    }
  });

  it('maps white to white, is the identity at severity 0, greys at achromatopsia', () => {
    for (const d of Deficiencies) {
      for (const s of [0.3, 0.6, 1]) {
        for (const v of apply(getColorVisionMatrix(Mat3(), d, s), [1, 1, 1])) expect(v, `${d} ${s}`).toBeCloseTo(1, 2);
      }
      expect(Array.from(getColorVisionMatrix(Mat3(), d, 0)), d).toEqual(Array.from(Mat3.identity()));
    }
    const [r, g, b] = apply(getColorVisionMatrix(Mat3(), 'achromatopsia', 1), [0.9, 0.2, 0.4]);
    expect(r).toBeCloseTo(g, 6);
    expect(g).toBeCloseTo(b, 6);
    // red and green by hue (r / (r + g), lightness aside): a deuteranope tells them apart less than normal vision does,
    // a deuteranomal person in between
    const hue = (c: number[]) => c[0] / (c[0] + c[1]);
    const apart = (s: number) => {
      const m = getColorVisionMatrix(Mat3(), 'deutan', s);
      return Math.abs(hue(apply(m, [1, 0, 0])) - hue(apply(m, [0, 1, 0])));
    };
    expect(apart(1)).toBeLessThan(0.05);
    expect(apart(1)).toBeLessThan(apart(0.6));
    expect(apart(0.6)).toBeLessThan(apart(0));
  });

  it('has presets by prevalence, each valid, the most common first and the default', () => {
    expect(ColorVisionPresets[0][1]).toMatch(/^Deuteranomaly/);
    expect(PD.getDefaultValues(ColorVisionParams)).toEqual(ColorVisionPresets[0][0]);
    for (const [values] of ColorVisionPresets) {
      expect(Deficiencies).toContain(values.deficiency);
      expect(values.severity).toBeGreaterThan(0);
      expect(values.severity).toBeLessThanOrEqual(1);
    }
  });

  it('draws where on with a severity; last of all, its slider live', () => {
    const scene = undefined as never;
    const on = { name: 'on' as const, params: PD.getDefaultValues(ColorVisionParams) };
    expect(ColorVisionEffect.isEnabled(on, scene)).toBe(true);
    expect(ColorVisionEffect.isEnabled({ ...on, params: { ...on.params, severity: 0 } }, scene)).toBe(false);
    expect(ColorVisionEffect.stage).toBe('final');
    expect(ColorVisionEffect.after).toEqual(['sharpen']);
    expect(ColorVisionParams.severity.immediateUpdate).toBe(true);
  });
});
