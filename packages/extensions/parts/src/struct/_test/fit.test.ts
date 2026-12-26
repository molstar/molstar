/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fitted } from '../scene/fit.js';

const atoms = [
  [0, 0, 0],
  [10, 80, 5],
  [-12, -30, 25],
  [6, 20, -18],
];
const loci = {
  elements: [
    {
      unit: {
        elements: [0, 1, 2, 3],
        conformation: { position: (i: number, out: number[]) => void atoms[i].forEach((v, k) => (out[k] = v)) },
      },
      indices: new Int32Array([0, 1, 2, 3]),
    },
  ],
} as never;
const camera = {
  position: [0, 0, 100],
  target: [0, 0, 0],
  up: [0, 1, 0],
  fov: 45,
  projection: 'perspective',
  near: 1,
  far: 1000,
  radius: 10,
} as const;

/** How far out each atom is: 1 is the picture's edge. */
function edges(c: NonNullable<ReturnType<typeof fitted>>, aspect: number, isDeep: boolean) {
  const dot = (a: readonly number[], b: readonly number[]) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const back = c.position.map((v, i) => v - c.target[i]);
  const far = Math.hypot(...back);
  const z = back.map((v) => v / far);
  const y = c.up;
  const x = [y[1] * z[2] - y[2] * z[1], y[2] * z[0] - y[0] * z[2], y[0] * z[1] - y[1] * z[0]];
  const tan = Math.tan(Math.PI / 8);
  return atoms.map((a) => {
    const q = a.map((v, i) => v - c.target[i]);
    const depth = isDeep ? far - dot(q, z) : far;
    return Math.max(Math.abs(dot(q, x)) / (tan * aspect * depth), Math.abs(dot(q, y)) / (tan * depth));
  });
}

describe('a place framed to fill the picture', () => {
  it.each([
    [0.5, 'perspective', undefined],
    [2, 'perspective', undefined],
    [1, 'orthographic', undefined],
    [1, 'perspective', [1, 0.2, 0]],
    [1, 'perspective', [0, 1, 0]],
  ] as const)('aspect %s, %s, from %s: every atom is in it, one near its edge', (aspect, projection, from) => {
    const c = fitted(loci, { ...camera, projection }, aspect, from)!;
    const out = edges(c, aspect, projection === 'perspective');
    expect(Math.max(...out)).toBeLessThan(1);
    expect(Math.max(...out)).toBeGreaterThan(0.8);
  });

  it.each([[[1, 0.2, 0]], [[0, 1, 0]]] as const)(
    'from %s it is the same picture whatever was looked at before',
    (from) => {
      const turned = { ...camera, up: [0.6, 0, 0.8], position: [30, 5, -60] } as const;
      expect(fitted(loci, turned, 1, from)).toEqual(fitted(loci, camera, 1, from));
    },
  );

  it('nothing is no camera', () => {
    expect(fitted({ elements: [] } as never, camera, 1)).toBeUndefined();
  });
});
