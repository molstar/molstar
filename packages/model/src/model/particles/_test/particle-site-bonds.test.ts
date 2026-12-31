/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { ParticleSites } from '../particle-list.js';
import { getParticleSiteBonds, prepareParticleSiteBonds } from '../particle-site-bonds.js';

function createSites(atoms: readonly (readonly [element: number, x: number, y: number, z: number])[]): ParticleSites {
  return {
    count: atoms.length,
    positions: new Float32Array(atoms.flatMap(([, x, y, z]) => [x, y, z])),
    radii: new Float32Array(atoms.length).fill(1.7),
    elements: Uint8Array.from(atoms, ([e]) => e),
  };
}

const getPairs = (sites: ParticleSites) => {
  const { count, a, b } = getParticleSiteBonds(sites);
  return Array.from({ length: count }, (_, i) => [Math.min(a[i], b[i]), Math.max(a[i], b[i])].join('-')).sort();
};

describe('the bonds of sites', () => {
  it('are pairs within their elements’ thresholds, none of two hydrogens or a bead', () => {
    // C-C, C-H, an H next to that H, a bead at the first carbon, an oxygen too far
    const sites = createSites([
      [6, 0, 0, 0],
      [6, 1.5, 0, 0],
      [1, 2.0, 1.0, 0],
      [1, 2.6, 1.0, 0],
      [0, 0, 1.2, 0],
      [8, -2.2, 0, 0],
    ]);
    expect(getPairs(sites)).toEqual(['0-1', '1-2']);
  });

  it('are none of two sites at one place or of an element past the table', () => {
    const sites = createSites([
      [6, 0, 0, 0],
      [6, 0, 0, 0],
      [200, 1.4, 0, 0],
    ]);
    expect(getPairs(sites)).toEqual([]);
  });

  it('are the same found before in turns', async () => {
    const atoms = Array.from({ length: 300 }, (_, i) => [6, (i % 30) * 1.4, Math.floor(i / 30) * 1.4, 0] as const);
    const turns = createSites(atoms);
    await prepareParticleSiteBonds(turns, 0);
    expect(getPairs(turns)).toEqual(getPairs(createSites(atoms)));
  });

  it('are none of a coarse read or of beads alone', () => {
    const sites = createSites([
      [6, 0, 0, 0],
      [6, 1.5, 0, 0],
    ]);
    expect(getPairs(sites)).toEqual(['0-1']);
    expect(getPairs({ ...sites, stride: 10 })).toEqual([]);
    expect(getPairs({ ...sites, elements: undefined })).toEqual([]);
  });

  it('are found across cells as by testing every pair, a metal’s longer ones too', () => {
    let seed = 1;
    const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const kinds = [1, 6, 6, 6, 7, 8, 16, 30];
    const at = () => random() * 14 - 7;
    const atoms = Array.from({ length: 400 }, () => [kinds[Math.floor(random() * 8)], at(), at(), at()] as const);
    const sites = createSites(atoms);
    const pairs: string[] = [];
    const p = sites.positions;
    for (let i = 0; i < 400; ++i) {
      for (let j = i + 1; j < 400; ++j) {
        // two sites alone: one cell
        const d = Math.hypot(p[i * 3] - p[j * 3], p[i * 3 + 1] - p[j * 3 + 1], p[i * 3 + 2] - p[j * 3 + 2]);
        if (d < 4 && getPairs(createSites([atoms[i], atoms[j]])).length) pairs.push(`${i}-${j}`);
      }
    }
    expect(pairs.length).toBeGreaterThan(300);
    expect(getPairs(sites)).toEqual(pairs.sort());
  });
});
