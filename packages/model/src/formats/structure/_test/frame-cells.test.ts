/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { radToDeg } from '@molstar/core/math/misc';
import { parseNctraj } from '@molstar/io/reader/nctraj/parser';
import { parseTrr } from '@molstar/io/reader/trr/parser';
import { coordinatesFromNctraj } from '@molstar/model/formats/structure/nctraj';
import { coordinatesFromTrr } from '@molstar/model/formats/structure/trr';
import { type NetcdfOptions, netcdf, type TrrRecord, trr } from './trajectory-files.js';

async function nctrajCell(options: NetcdfOptions) {
  const r = await parseNctraj(netcdf(options)).run();
  if (r.isError) throw new Error(r.message);
  return (await coordinatesFromNctraj(r.result).run()).frames[0].cell;
}

async function readTrr(records: TrrRecord[], double: boolean) {
  const r = await parseTrr(trr(records, { double })).run();
  if (r.isError) throw new Error(r.message);
  return coordinatesFromTrr(r.result).run();
}

describe('NetCDF cells', () => {
  it('a truncated octahedron keeps its angles', async () => {
    const angle = 109.4712206;
    const cell = (await nctrajCell({ cellLengths: [40, 40, 40], cellAngles: [angle, angle, angle] }))!;
    expect([...cell.size]).toEqual([40, 40, 40]);
    for (const a of cell.anglesInRadians) expect(radToDeg(a)).toBeCloseTo(angle, 5);
    // 4 / (3 √3) of the cube
    expect(cell.volume / 40 ** 3).toBeCloseTo(0.7698, 4);
  });

  it('a triclinic cell has each angle in its place', async () => {
    const cell = (await nctrajCell({ cellLengths: [30, 40, 50], cellAngles: [70, 80, 100] }))!;
    expect([...cell.size]).toEqual([30, 40, 50]);
    [70, 80, 100].forEach((a, i) => expect(radToDeg(cell.anglesInRadians[i])).toBeCloseTo(a, 5));
  });

  it('is rectangular without angles, and none without lengths', async () => {
    const cell = (await nctrajCell({ cellLengths: [30, 40, 50] }))!;
    for (const a of cell.anglesInRadians) expect(radToDeg(a)).toBeCloseTo(90, 5);
    expect(cell.volume).toBeCloseTo(30 * 40 * 50, 2);
    expect(await nctrajCell({})).toBeUndefined();
    // a run without a box, written with a cell of zeros
    expect(await nctrajCell({ cellLengths: [0, 0, 0], cellAngles: [0, 0, 0] })).toBeUndefined();
  });
});

describe('TRR precision', () => {
  const x = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6];
  for (const double of [false, true]) {
    it(`reads ${double ? 'double' : 'single'} precision frames without a box`, async () => {
      const c = await readTrr(
        [
          { time: 1.5, x },
          { time: 2.5, x, v: x, f: x },
        ],
        double,
      );
      expect(c.frames.map((f) => f.time.value)).toEqual([1.5, 2.5]);
      for (const f of c.frames) {
        expect(f.cell).toBeUndefined();
        [1, 4, 2, 5, 3, 6].forEach((v, i) => expect([...f.x, ...f.y, ...f.z][i]).toBeCloseTo(v, 5));
      }
    });

    it(`takes ${double ? 'double' : 'single'} precision from velocities, then forces`, async () => {
      const c = await readTrr(
        [
          { time: 1, v: x },
          { time: 2, f: x },
          { time: 3, x },
        ],
        double,
      );
      expect(c.frames.map((f) => f.time.value)).toEqual([3]);
    });
  }

  it('says so when a record holds nothing to tell the precision by', async () => {
    const r = await parseTrr(trr([{ time: 1 }])).run();
    expect(r.isError && r.message).toContain('precision');
  });
});
