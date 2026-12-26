/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Column } from '@molstar/core/data/db';
import { parseGRO } from '@molstar/io/reader/gro/parser';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import { parseNctraj } from '@molstar/io/reader/nctraj/parser';
import { parseTrr } from '@molstar/io/reader/trr/parser';
import { trajectoryFromGRO } from '@molstar/model/formats/structure/gro';
import {
  coordinatesFromLammpsTrajectory,
  trajectoryFromLammpsTrajectory,
} from '@molstar/model/formats/structure/lammps-trajectory';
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

  describe('LAMMPS dumps', () => {
    const dump = (columns: string, frames: string[][], units?: string) =>
      frames
        .map(
          (rows, i) =>
            `${units && i === 0 ? `ITEM: UNITS\n${units}\n` : ''}ITEM: TIMESTEP\n${i}\nITEM: NUMBER OF ATOMS\n${rows.length}\nITEM: BOX BOUNDS pp pp pp\n0 90\n0 90\n0 90\nITEM: ATOMS ${columns}\n${rows.join('\n')}\n`,
        )
        .join('');
    const Columns = 'id type x y z vx vy vz fx fy fz';
    // atom 2 first: V and F are in the order of the ids
    const Rows = ['2 1 5 0 0 4 5 6 40 50 60', '1 1 0 0 0 1 2 3 10 20 30'];

    async function read(text: string) {
      const parsed = await parseLammpsTrajectory(text).run();
      if (parsed.isError) throw new Error(parsed.message);
      return parsed.result;
    }

    // to Å/ps and kcal/mol/Å
    for (const [style, v, f] of [
      ['real', 1000, 1],
      ['metal', 1, 23.0605],
      ['electron', 529.177, 1185.82],
      ['nano', 0.01, 0.0143933],
      ['lj', 1, 1],
    ] as const) {
      it(`in ${style} units, by atom id`, async () => {
        const [frame] = (await coordinatesFromLammpsTrajectory(await read(dump(Columns, [Rows])), style).run()).frames;
        expectScaled(velocities(frame), V, v);
        expectScaled(forces(frame), F, f);
      });
    }

    it('the units the dump states are its units, whatever was asked', async () => {
      const file = await read(dump(Columns, [Rows, Rows], 'metal'));
      const { frames } = await coordinatesFromLammpsTrajectory(file, 'real').run();
      for (const frame of frames) expectScaled(velocities(frame), V, 1);
      const nano = await read(dump(Columns, [Rows], 'nano'));
      const model = (await trajectoryFromLammpsTrajectory(nano).run()).representative;
      expect([...(model.atomicConformation.x as Float32Array)]).toEqual([0, 50]);
    });

    it("are on each frame's model, also when its atoms change; a dump without them has none", async () => {
      const file = await read(dump(Columns, [Rows, ['3 1 0 0 0 7 8 9 70 80 90']], 'metal'));
      const trajectory = await trajectoryFromLammpsTrajectory(file).run();
      const vx = [0, 1].map((i) => Model.Velocities.get(trajectory.getFrameAtIndex(i) as Model)?.vx);
      expect(vx.map((a) => [...(a as Float32Array)])).toEqual([[1, 4], [7]]);
      const none = (await trajectoryFromLammpsTrajectory(await read(dump('id type x y z', [['1 1 0 0 0']]))).run())
        .representative;
      expect([Model.Velocities.get(none), Model.Forces.get(none)]).toEqual([undefined, undefined]);
    });
  });

  it("GRO: from nm/ps, on the model in its order of atoms, with each frame's own", async () => {
    const row = (residue: string, atom: string, i: number, v?: number) =>
      `${residue}${atom.padStart(5)}${`${i}`.padStart(5)}${`   0.${i}00   0.000   0.000`}${v === undefined ? '' : `  ${v.toFixed(4)}  0.0000 -0.5000`}\n`;
    const frame = (v?: number) =>
      `t\n3\n${row('    1SOL  ', 'OW', 1, v)}${row('    2ALA  ', 'N', 2, v && v + 1)}${row('    3SOL  ', 'OW3', 3, v && v + 2)}   3.0   3.0   3.0\n`;
    const load = async (text: string) => {
      const parsed = await parseGRO(text).run();
      if (parsed.isError) throw new Error(parsed.message);
      const trajectory = await trajectoryFromGRO(parsed.result).run();
      return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
    };
    const models = await load(frame(1) + frame(4));
    /** Each atom's velocity by its name */
    const byName = (m: Model) => {
      const v = Model.Velocities.get(m)!;
      const names = m.atomicHierarchy.atoms.label_atom_id;
      return Object.fromEntries(Array.from(v.vx, (x, i) => [names.value(i), [x, v.vy[i], v.vz[i]]]));
    };
    // the model has the waters together
    expect(Array.from(models[0].atomicHierarchy.atomSourceIndex.toArray())).toEqual([0, 2, 1]);
    expect(models.map(byName)).toEqual([
      { OW: [10, 0, -5], N: [20, 0, -5], OW3: [30, 0, -5] },
      { OW: [40, 0, -5], N: [50, 0, -5], OW3: [60, 0, -5] },
    ]);
    expect(Model.Velocities.get(models[0])).toBe(Model.Velocities.get(models[0]));
    expect(Model.Velocities.get((await load(frame()))[0])).toBeUndefined();
  });
});
