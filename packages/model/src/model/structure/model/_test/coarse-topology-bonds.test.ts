/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseTop } from '@molstar/io/reader/top/parser';
import { topologyFromTop } from '@molstar/model/formats/structure/top';
import { Structure, Unit } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model } from '../model.js';

type Atom = [name: string, residue: number, residueName: string, mass: number];

/** The bonds shown, as pairs of 1-based atoms, in the last frame of a topology with frames of coordinates (Å). */
async function shownBonds(atoms: Atom[], bonds: [number, number][], ...frames: [number, number, number][][]) {
  const top = `[ moleculetype ]
M 1
[ atoms ]
${atoms.map(([name, residue, residueName, mass], i) => `${i + 1} T ${residue} ${residueName} ${name} ${i + 1} 0.0 ${mass}`).join('\n')}
[ bonds ]
${bonds.map(([a, b]) => `${a} ${b} 1`).join('\n')}
[ system ]
S
[ molecules ]
M 1
`;
  const parsed = await parseTop(top).run();
  if (parsed.isError) throw new Error(parsed.message);
  const topology = await topologyFromTop(parsed.result).run();
  const coordinates = Coordinates.create(
    frames.map(
      (xyz, i): Frame => ({
        elementCount: atoms.length,
        time: Time(i, 'ps'),
        x: xyz.map((p) => p[0]),
        y: xyz.map((p) => p[1]),
        z: xyz.map((p) => p[2]),
        xyzOrdering: { isIdentity: true },
      }),
    ),
    Time(1, 'ps'),
    Time(0, 'ps'),
  );
  const trajectory = await Model.trajectoryFromTopologyAndCoordinates(topology, coordinates).run();
  const model = trajectory.getFrameAtIndex(frames.length - 1) as Model;
  expect(Model.FrameTime.get(model)).toEqual({ value: frames.length - 1, unit: 'ps' });
  const source = model.atomicHierarchy.atomSourceIndex;
  const shown = new Set<string>();
  const add = (a: number, b: number) => shown.add([source.value(a) + 1, source.value(b) + 1].sort().join('-'));
  const structure = Structure.ofModel(model);
  for (const u of structure.units) {
    if (!Unit.isAtomic(u)) continue;
    for (let i = 0; i < u.bonds.edgeCount * 2; i++) add(u.elements[u.bonds.a[i]], u.elements[u.bonds.b[i]]);
  }
  for (const e of structure.interUnitBonds.edges) {
    const [a, b] = [structure.unitMap.get(e.unitA), structure.unitMap.get(e.unitB)];
    add(a.elements[e.indexA], b.elements[e.indexB]);
  }
  return [...shown].sort();
}

describe('the bonds a topology lists', () => {
  // Martini: backbone beads 3.5 Å apart, side chain beads up to 4 Å from them
  const beads: Atom[] = [
    ['BB', 1, 'LYS', 72],
    ['SC1', 1, 'LYS', 54],
    ['SC2', 1, 'LYS', 54],
    ['BB', 2, 'LEU', 72],
    ['SC1', 2, 'LEU', 54],
    ['BB', 3, 'GLY', 72],
  ];
  const listed: [number, number][] = [
    [1, 2],
    [2, 3],
    [1, 4],
    [4, 5],
    [4, 6],
  ];
  const at: [number, number, number][] = [
    [0, 0, 0],
    [0, 4, 0],
    [0, 7.6, 0],
    [3.5, 0, 0],
    [3.5, -4, 0],
    [7, 0, 0],
  ];

  it('between beads are shown at the distances of beads', async () => {
    expect(await shownBonds(beads, listed, at)).toEqual(['1-2', '1-4', '2-3', '4-5', '4-6']);
  });

  it('are not shown across the box, where a frame has a molecule in two parts', async () => {
    const wrapped = at.map((p, i): [number, number, number] => (i === 5 ? [p[0] - 60, p[1], p[2]] : p));
    expect(await shownBonds(beads, listed, at, wrapped)).toEqual(['1-2', '1-4', '2-3', '4-5']);
  });

  it('between atoms keep the limits of their elements', async () => {
    const atoms: Atom[] = [
      ['N', 1, 'ALA', 14.007],
      ['CA', 1, 'ALA', 12.011],
      ['C', 1, 'ALA', 12.011],
      ['O', 1, 'ALA', 15.999],
      ['CB', 1, 'ALA', 12.011],
    ];
    const xyz: [number, number, number][] = [
      [0, 0, 0],
      [1.46, 0, 0],
      [2, 1.42, 0],
      [1.2, 2.35, 0],
      [5.4, 0, 0],
    ];
    const bonds: [number, number][] = [
      [1, 2],
      [2, 3],
      [3, 4],
      [2, 5],
    ];
    // CA-CB at 3.9 Å
    expect(await shownBonds(atoms, bonds, xyz)).toEqual(['1-2', '2-3', '3-4']);
  });
});
