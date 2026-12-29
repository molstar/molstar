/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { degToRad } from '@molstar/core/math/misc';
import type { DcdFile } from '@molstar/io/reader/dcd/parser';
import { coordinatesFromDcd } from '../dcd.js';

/** A one-atom DCD with the cell as the file stores it: A, gamma, B, beta, alpha, C */
function dcd(cell: [number, number, number, number, number, number]): DcdFile {
  return {
    header: { NSET: 1, ISTART: 0, NSAVC: 1, NAMNF: 0, DELTA: 0, TITLE: '', NATOM: 1 },
    frames: [{ elementCount: 1, x: [0], y: [0], z: [0], cell }],
  };
}

async function read(cell: Parameters<typeof dcd>[0]) {
  const coordinates = await coordinatesFromDcd(dcd(cell)).run();
  return coordinates.frames[0].cell!;
}

function expectCell(cell: Awaited<ReturnType<typeof read>>, size: number[], angles: number[]) {
  for (let i = 0; i < 3; i++) {
    expect(cell.size[i]).toBeCloseTo(size[i], 5);
    expect(cell.anglesInRadians[i]).toBeCloseTo(degToRad(angles[i]), 5);
  }
}

describe('the cell of a DCD frame', () => {
  const [alpha, beta, gamma] = [80, 95, 110];

  it('reads angles in degrees as alpha, beta, gamma', async () => {
    expectCell(await read([30, gamma, 40, beta, alpha, 50]), [30, 40, 50], [alpha, beta, gamma]);
  });

  it('reads angles given as cosines as alpha, beta, gamma', async () => {
    const cos = (a: number) => Math.cos(degToRad(a));
    expectCell(await read([30, cos(gamma), 40, cos(beta), cos(alpha), 50]), [30, 40, 50], [alpha, beta, gamma]);
  });

  it('reads an angle of 0 as 90 degrees', async () => {
    // beyond 1 so that the angles are not taken as cosines
    expectCell(await read([30, 0, 40, 95, 0, 50]), [30, 40, 50], [90, 95, 90]);
  });
});
