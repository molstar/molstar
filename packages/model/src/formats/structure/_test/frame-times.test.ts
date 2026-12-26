/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import type { DcdFile } from '@molstar/io/reader/dcd/parser';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import { parseNctraj } from '@molstar/io/reader/nctraj/parser';
import { parseTrr } from '@molstar/io/reader/trr/parser';
import { parseXtc } from '@molstar/io/reader/xtc/parser';
import { coordinatesFromDcd } from '@molstar/model/formats/structure/dcd';
import { coordinatesFromLammpsTrajectory } from '@molstar/model/formats/structure/lammps-trajectory';
import { coordinatesFromNctraj } from '@molstar/model/formats/structure/nctraj';
import { coordinatesFromTrr } from '@molstar/model/formats/structure/trr';
import { coordinatesFromXtc } from '@molstar/model/formats/structure/xtc';
import type { Coordinates } from '@molstar/model/model/structure/coordinates';
import { netcdf, trr, xtc } from './trajectory-files.js';

/** A pause, a join and a change of stride: not the first interval repeated. */
const Uneven = [10, 12, 14, 100, 101];

const times = (c: Coordinates) => c.frames.map((f) => f.time.value);
const units = (c: Coordinates) => [...new Set(c.frames.map((f) => f.time.unit))];

async function read<T>(task: { run(): Promise<{ isError: true; message: string } | { isError: false; result: T }> }) {
  const r = await task.run();
  if (r.isError) throw new Error(r.message);
  return r.result;
}

describe('the times of frames are those of the file', () => {
  /** AKMA time units in a picosecond */
  const akma = 1 / 0.04888821;
  const dcd = (header: Partial<DcdFile['header']>): DcdFile => ({
    header: { NSET: 3, ISTART: 0, NSAVC: 1, NAMNF: 0, DELTA: 0, TITLE: '', NATOM: 1, ...header },
    frames: [0, 1, 2].map(() => ({ elementCount: 1, x: [0], y: [0], z: [0] })),
  });

  it('DCD: a 2 fs step saved every 1000 steps is 2 ps a frame', async () => {
    const c = await coordinatesFromDcd(dcd({ ISTART: 1000, NSAVC: 1000, DELTA: 0.002 * akma })).run();
    expect(units(c)).toEqual(['ps']);
    [2, 4, 6].forEach((t, i) => expect(times(c)[i]).toBeCloseTo(t, 4));
    expect(c.deltaTime.value).toBeCloseTo(2, 4);
    expect(c.timeOffset.value).toBeCloseTo(2, 4);
    expect(c.frames.map((f) => f.step)).toEqual([1000, 2000, 3000]);
  });

  it('DCD: without a time step, the simulation steps', async () => {
    const c = await coordinatesFromDcd(dcd({ ISTART: 500, NSAVC: 250 })).run();
    expect(units(c)).toEqual(['step']);
    expect(times(c)).toEqual([500, 750, 1000]);
  });

  it('XTC: picoseconds, uneven', async () => {
    const c = await coordinatesFromXtc(await read(parseXtc(xtc(Uneven)))).run();
    expect(units(c)).toEqual(['ps']);
    expect(times(c)).toEqual(Uneven);
  });

  it('TRR: picoseconds, uneven', async () => {
    const file = trr(Uneven.map((time) => ({ time, box: [1, 0, 0, 0, 1, 0, 0, 0, 1], x: [0, 0, 0] })));
    const c = await coordinatesFromTrr(await read(parseTrr(file))).run();
    expect(units(c)).toEqual(['ps']);
    expect(times(c)).toEqual(Uneven);
  });

  it('TRR: a record without positions takes no time from the frames after it', async () => {
    const box = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    const file = trr([
      { time: 0, box, x: [0.1, 0, 0] },
      { time: 5, box: [9, 0, 0, 0, 9, 0, 0, 0, 9], v: [1, 1, 1] },
      { time: 10, box: [2, 0, 0, 0, 2, 0, 0, 0, 2], x: [0.2, 0, 0] },
    ]);
    const c = await coordinatesFromTrr(await read(parseTrr(file))).run();
    expect(times(c)).toEqual([0, 10]);
    expect(c.frames.map((f) => Math.round(f.cell!.size[0]))).toEqual([10, 20]);
  });

  it('NetCDF: picoseconds, uneven', async () => {
    const c = await coordinatesFromNctraj(await read(parseNctraj(netcdf({ times: Uneven })))).run();
    expect(units(c)).toEqual(['ps']);
    expect(times(c)).toEqual(Uneven);
  });

  it("NetCDF: LAMMPS's femtoseconds and scale factor; the index without times", async () => {
    // LAMMPS writes the step, with the time step as the scale factor
    const fs = netcdf({ times: [0, 1000, 5000], timeUnits: 'femtosecond', timeScale: 2 });
    const c = await coordinatesFromNctraj(await read(parseNctraj(fs))).run();
    expect(units(c)).toEqual(['ps']);
    expect(times(c)).toEqual([0, 2, 10]);

    const reduced = netcdf({ times: [0, 1000, 5000], timeUnits: 'lj' });
    expect(units(await coordinatesFromNctraj(await read(parseNctraj(reduced))).run())).toEqual(['step']);

    const none = await coordinatesFromNctraj(await read(parseNctraj(netcdf({ frames: 3 })))).run();
    expect(units(none)).toEqual(['step']);
    expect(times(none)).toEqual([0, 1, 2]);
  });

  it('LAMMPS dump: the steps it was written at, uneven', async () => {
    const steps = [0, 100, 1000, 10000];
    const dump = steps
      .map(
        (s) =>
          `ITEM: TIMESTEP\n${s}\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS id mol type x y z\n1 1 1 0 0 0\n`,
      )
      .join('');
    const c = await coordinatesFromLammpsTrajectory(await read(parseLammpsTrajectory(dump))).run();
    expect(units(c)).toEqual(['step']);
    expect(times(c)).toEqual(steps);
    expect(c.frames.map((f) => f.step)).toEqual(steps);
  });
});
