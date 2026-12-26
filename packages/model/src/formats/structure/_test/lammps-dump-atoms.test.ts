/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import { trajectoryFromLammpsTrajectory } from '@molstar/model/formats/structure/lammps-trajectory';
import type { Model } from '@molstar/model/model/structure/model';

/** A dump of frames, each its atom rows. */
const dump = (columns: string, ...frames: string[][]) =>
  frames
    .map(
      (rows, i) =>
        `ITEM: TIMESTEP\n${i}\nITEM: NUMBER OF ATOMS\n${rows.length}\nITEM: BOX BOUNDS pp pp pp\n0 90\n0 90\n0 90\nITEM: ATOMS ${columns}\n${rows.join('\n')}\n`,
    )
    .join('');

async function models(text: string): Promise<Model[]> {
  const parsed = await parseLammpsTrajectory(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromLammpsTrajectory(parsed.result).run();
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** The x of each atom by its id. */
const xOfId = (m: Model) => {
  const { atomId, x } = m.atomicConformation;
  return Object.fromEntries(Array.from({ length: x.length }, (_, i) => [atomId.value(i), x[i]]));
};

describe('a LAMMPS dump of a part of the atoms', () => {
  for (const [name, [a, b, c]] of [
    ['consecutive ids', [101, 102, 103]],
    ['ids with gaps', [7, 20, 5000]],
  ] as const) {
    it(`${name}: each atom keeps its coordinates when the order changes`, async () => {
      const frames = await models(
        dump(
          'id mol type x y z',
          [`${b} 1 1 20 0 0`, `${a} 1 1 10 0 0`, `${c} 1 1 30 0 0`],
          [`${c} 1 1 31 0 0`, `${a} 1 1 11 0 0`, `${b} 1 1 21 0 0`],
          [`${a} 1 1 12 0 0`, `${b} 1 1 22 0 0`, `${c} 1 1 32 0 0`],
        ),
      );
      expect(frames.map(xOfId)).toEqual([
        { [a]: 10, [b]: 20, [c]: 30 },
        { [a]: 11, [b]: 21, [c]: 31 },
        { [a]: 12, [b]: 22, [c]: 32 },
      ]);
    });
  }
});

describe('the element column of a LAMMPS dump', () => {
  it("gives the atoms' elements, in id order; the atoms are named by their types", async () => {
    const [m] = await models(
      dump('id mol type element x y z', ['2 1 2 O 1.6 0 0', '1 1 1 Si 0 0 0', '3 1 2 o 0 1.6 0']),
    );
    const { type_symbol, label_atom_id } = m.atomicHierarchy.atoms;
    expect([0, 1, 2].map((i) => type_symbol.value(i))).toEqual(['SI', 'O', 'O']);
    expect([0, 1, 2].map((i) => label_atom_id.value(i))).toEqual(['1', '2', '2']);
    expect([...m.atomicHierarchy.derived.atom.atomicNumber]).toEqual([14, 8, 8]);
  });

  it('a name that is no element gives none: the type, as without the column', async () => {
    const [m] = await models(dump('id mol type element x y z', ['1 1 1 bead 0 0 0', '2 1 2 C 4 0 0']));
    const { type_symbol } = m.atomicHierarchy.atoms;
    expect([0, 1].map((i) => type_symbol.value(i))).toEqual(['1', 'C']);
  });
});
