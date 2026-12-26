/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import {
  coordinatesFromLammpsTrajectory,
  trajectoryFromLammpsTrajectory,
} from '@molstar/model/formats/structure/lammps-trajectory';
import { Model } from '@molstar/model/model/structure/model';
import { ModelPeriodicity } from '@molstar/model/model/structure/model/periodic';

/** A dump of frames 100 steps apart, each its atom rows, in a box of 90 Å (the later ones grow by 1 Å a frame). */
const dump = (columns: string, ...frames: string[][]) =>
  frames
    .map(
      (rows, i) =>
        `ITEM: TIMESTEP\n${i * 100}\nITEM: NUMBER OF ATOMS\n${rows.length}\nITEM: BOX BOUNDS pp pp pp\n0 ${90 + i}\n0 90\n0 90\nITEM: ATOMS ${columns}\n${rows.join('\n')}\n`,
    )
    .join('');

async function parse(text: string) {
  const parsed = await parseLammpsTrajectory(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return parsed.result;
}

const load = async (text: string) => trajectoryFromLammpsTrajectory(await parse(text)).run();

async function models(text: string): Promise<Model[]> {
  const trajectory = await load(text);
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** Each atom's element (or type) and x by its id. */
const atoms = (m: Model) => {
  const { atomId, x } = m.atomicConformation;
  const { type_symbol } = m.atomicHierarchy.atoms;
  return Object.fromEntries(
    Array.from({ length: x.length }, (_, i) => [atomId.value(i), [type_symbol.value(i), x[i]]]),
  );
};

const Columns = 'id mol type element x y z';

describe('a LAMMPS dump whose atoms change between frames', () => {
  it('at the same count: each frame has its own atoms', async () => {
    const frames = await models(
      dump(
        Columns,
        ['101 1 1 C 10 0 0', '102 1 2 O 20 0 0', '103 1 3 N 30 0 0'],
        ['104 2 4 S 41 0 0', '101 1 1 C 11 0 0', '102 1 2 O 21 0 0'],
      ),
    );
    expect(frames.map(atoms)).toEqual([
      { 101: ['C', 10], 102: ['O', 20], 103: ['N', 30] },
      { 101: ['C', 11], 102: ['O', 21], 104: ['S', 41] },
    ]);
  });

  it('with their count: each frame has its own atoms', async () => {
    const frames = await models(
      dump(
        Columns,
        ['1 1 1 C 10 0 0', '2 1 2 O 20 0 0'],
        ['3 1 3 N 31 0 0', '1 1 1 C 11 0 0', '2 1 2 O 21 0 0'],
        ['2 1 2 O 22 0 0'],
      ),
    );
    expect(frames.map(atoms)).toEqual([
      { 1: ['C', 10], 2: ['O', 20] },
      { 1: ['C', 11], 2: ['O', 21], 3: ['N', 31] },
      { 2: ['O', 22] },
    ]);
  });

  it('frames with the atoms of the frame before share its topology; index, time and box are the frame’s', async () => {
    const a = ['1 1 1 C 10 0 0', '2 1 2 O 20 0 0'];
    const b = ['1 1 1 C 10 0 0', '3 1 3 N 30 0 0'];
    const frames = await models(dump(Columns, a, [...a].reverse(), b, b));
    const [h0, h1, h2, h3] = frames.map((m) => m.atomicHierarchy);
    expect([h1 === h0, h2 === h0, h3 === h2]).toEqual([true, false, true]);
    expect(frames.map((m) => m.modelNum)).toEqual([0, 1, 2, 3]);
    expect(frames.map((m) => Model.TrajectoryInfo.get(m))).toEqual([0, 1, 2, 3].map((index) => ({ index, size: 4 })));
    expect(frames.map((m) => Model.FrameTime.get(m)?.step)).toEqual([0, 100, 200, 300]);
    expect(frames.map((m) => Model.PeriodicBox.get(m)?.basis[0])).toEqual([90, 91, 92, 93]);
  });

  it('without ids the atoms cannot be told apart: one topology, another only for another count', async () => {
    const frames = await models(dump('type x y z', ['1 10 0 0', '2 20 0 0'], ['1 11 0 0', '2 21 0 0'], ['1 12 0 0']));
    const [h0, h1, h2] = frames.map((m) => m.atomicHierarchy);
    expect([h1 === h0, h2 === h0]).toEqual([true, false]);
    expect(frames.map((m) => [...(m.atomicConformation.x as Float32Array)])).toEqual([[10, 20], [11, 21], [12]]);
  });

  it('is an error as the coordinates of a topology, which has the same atoms in every frame', async () => {
    const a = ['1 1 1 C 10 0 0', '2 1 2 O 20 0 0'];
    const coordinates = async (...frames: string[][]) =>
      coordinatesFromLammpsTrajectory(await parse(dump(Columns, ...frames))).run();
    await expect(coordinates(a, ['1 1 1 C 10 0 0', '3 1 3 N 30 0 0'])).rejects.toThrow(
      /Frame 2 \(step 100\).*other atoms/,
    );
    await expect(coordinates(a, [a[0]])).rejects.toThrow(/Frame 2 \(step 100\).*other atoms/);
    expect((await coordinates(a, [...a].reverse())).frames.length).toBe(2);
  });

  it('a frame without atoms is an error that names it', async () => {
    await expect(load(dump(Columns, ['1 1 1 C 10 0 0'], []))).rejects.toThrow(
      'Frame 2 (step 100) of the LAMMPS dump has no atoms',
    );
  });

  it('no jumps between frames: a molecule is not moved as another one was', async () => {
    // atom 2 crossed the box 5 times before the first frame; atom 3 takes its place in the second and never did
    const trajectory = await load(
      dump(
        'id mol type x y z ix iy iz',
        ['1 1 1 10 0 0 0 0 0', '2 2 1 50 0 0 5 0 0'],
        ['1 1 1 10 0 0 0 0 0', '3 3 1 52 0 0 0 0 0'],
      ),
    );
    const m = await ModelPeriodicity.applyNoJump(trajectory, 1);
    expect([...(m.atomicConformation.x as Float32Array)]).toEqual([10, 52]);
  });
});
