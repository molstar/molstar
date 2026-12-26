/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Column } from '@molstar/core/data/db';
import { parseGRO } from '@molstar/io/reader/gro/parser';
import { parseNctraj } from '@molstar/io/reader/nctraj/parser';
import { parseTrr } from '@molstar/io/reader/trr/parser';
import { trajectoryFromGRO } from '@molstar/model/formats/structure/gro';
import { coordinatesFromNctraj } from '@molstar/model/formats/structure/nctraj';
import { coordinatesFromTrr } from '@molstar/model/formats/structure/trr';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model } from '@molstar/model/model/structure/model';
import { type NetcdfOptions, netcdf, trr } from './trajectory-files.js';

/** x y z of each atom in turn */
const V = [1, 2, 3, 4, 5, 6];
const F = [10, 20, 30, 40, 50, 60];

const velocities = ({ velocities: v }: Frame) => v && [v.vx, v.vy, v.vz].map((a) => [...(a as Float32Array)]);
const forces = ({ forces: f }: Frame) => f && [f.fx, f.fy, f.fz].map((a) => [...(a as Float32Array)]);

/** `values` by component, times `scale` */
function expectScaled(actual: number[][] | undefined, values: number[], scale: number) {
  expect(actual).toBeDefined();
  for (let i = 0; i < values.length; i++) {
    const expected = values[i] * scale;
    expect(actual![i % 3][Math.floor(i / 3)] / expected).toBeCloseTo(1, 5);
  }
}

describe('the velocities (Å/ps) and forces (kcal/mol/Å) of frames', () => {
  for (const double of [false, true]) {
    it(`TRR, ${double ? 'double' : 'single'} precision: from nm/ps and kJ/mol/nm, where a frame has them`, async () => {
      const x = [0, 0, 0, 0, 0, 0];
      const parsed = await parseTrr(
        trr(
          [
            { time: 0, x, v: V, f: F },
            { time: 1, x },
            { time: 2, x, f: F },
          ],
          { double },
        ),
      ).run();
      if (parsed.isError) throw new Error(parsed.message);
      const { frames, hasVelocities, hasForces } = await coordinatesFromTrr(parsed.result).run();
      expect([hasVelocities, hasForces]).toEqual([true, true]);
      expectScaled(velocities(frames[0]), V, 10);
      expectScaled(forces(frames[0]), F, 1 / 41.84);
      expect([frames[1].velocities, frames[1].forces, frames[2].velocities]).toEqual([undefined, undefined, undefined]);
      expectScaled(forces(frames[2]), F, 1 / 41.84);
    });
  }

  async function nctraj(options: NetcdfOptions) {
    const parsed = await parseNctraj(netcdf(options)).run();
    if (parsed.isError) throw new Error(parsed.message);
    return (await coordinatesFromNctraj(parsed.result).run()).frames;
  }

  it("NetCDF: AMBER's scale factor applied", async () => {
    const [, frame] = await nctraj({ times: [0, 1], velocities: V, velocityScale: 20.455, forces: F });
    expectScaled(velocities(frame), V, 20.455);
    expectScaled(forces(frame), F, 1);
    const [none] = await nctraj({ times: [0] });
    expect([none.velocities, none.forces]).toEqual([undefined, undefined]);
  });

  it("NetCDF: LAMMPS's units, reduced ones as they are", async () => {
    const units = async (velocityUnits: string, forceUnits: string) =>
      (await nctraj({ times: [0], velocities: V, velocityUnits, forces: F, forceUnits }))[0];
    const real = await units('angstrom/femtosecond', '(Kcal/mol)/angstrom)');
    expectScaled(velocities(real), V, 1000);
    expectScaled(forces(real), F, 1);
    const metal = await units('angstrom/picosecond', 'eV/angstrom');
    expectScaled(velocities(metal), V, 1);
    expectScaled(forces(metal), F, 23.0605);
    const lj = await units('lj', 'lj');
    expectScaled(velocities(lj), V, 1);
    expectScaled(forces(lj), F, 1);
  });

  it("are on the frame's model, in its order of atoms", async () => {
    // three atoms whose order in the model is the reverse of the file's
    const gro = `t\n3\n    1ALA      N    1   0.000   0.000   0.000\n    1ALA     CB    2   0.100   0.000   0.000\n    2SOL     OW    3   0.200   0.000   0.000\n   1.0   1.0   1.0\n`;
    const parsed = await parseGRO(gro).run();
    if (parsed.isError) throw new Error(parsed.message);
    const model = (await trajectoryFromGRO(parsed.result).run()).representative;
    const reversed: Model = {
      ...model,
      atomicHierarchy: { ...model.atomicHierarchy, atomSourceIndex: Column.ofIntArray([2, 1, 0]) },
      _staticPropertyData: {},
    };
    const frame = (more: Partial<Frame>): Frame => ({
      elementCount: 3,
      time: Time(0, 'ps'),
      x: [0, 1, 2],
      y: [0, 0, 0],
      z: [0, 0, 0],
      xyzOrdering: { isIdentity: true },
      ...more,
    });
    const v = { vx: [10, 11, 12], vy: [20, 21, 22], vz: [30, 31, 32] };
    const f = { fx: [1, 2, 3], fy: [4, 5, 6], fz: [7, 8, 9] };
    const trajectory = Model.trajectoryFromModelAndCoordinates(
      reversed,
      Coordinates.create([frame({ velocities: v, forces: f }), frame({})], Time(1, 'ps'), Time(0, 'ps')),
    );
    const [a, b] = [0, 1].map((i) => trajectory.getFrameAtIndex(i) as Model);
    expect([...(a.atomicConformation.x as number[])]).toEqual([2, 1, 0]);
    const velocity = Model.Velocities.get(a)!;
    expect([velocity.vx, velocity.vy, velocity.vz].map((c) => [...(c as Float32Array)])).toEqual([
      [12, 11, 10],
      [22, 21, 20],
      [32, 31, 30],
    ]);
    const force = Model.Forces.get(a)!;
    expect([force.fx, force.fy, force.fz].map((c) => [...(c as Float32Array)])).toEqual([
      [3, 2, 1],
      [6, 5, 4],
      [9, 8, 7],
    ]);
    // made once, and the file's arrays stay as they are
    expect(Model.Velocities.get(a)).toBe(velocity);
    expect(v.vx).toEqual([10, 11, 12]);
    // other coordinates of the same frame keep them; a frame without them has none
    expect(Model.Velocities.get(Model.withAtomicConformation(a, b.atomicConformation))).toBe(velocity);
    expect([Model.Velocities.get(b), Model.Forces.get(b)]).toEqual([undefined, undefined]);
  });
});
