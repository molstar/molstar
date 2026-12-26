/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import type { Structure } from '@molstar/model/model/structure';
import { MolScriptBuilder } from '@molstar/struct-query-language/language/builder';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ModelFromTrajectory } from '@molstar/engine/state/transforms/structure/hierarchy';
import { createPlaybackPlugin } from '../../../animation/_test/harness.js';

const frame = (step: number, ...rows: string[]) =>
  `ITEM: TIMESTEP\n${step}\nITEM: NUMBER OF ATOMS\n${rows.length}\nITEM: BOX BOUNDS pp pp pp\n0 90\n0 90\n0 90\nITEM: ATOMS id mol type element x y z\n${rows.join('\n')}\n`;

it('the structure and its components follow a trajectory whose atoms change', async () => {
  const { plugin } = await createPlaybackPlugin(DefaultPluginSpec());
  const dump =
    frame(0, '1 1 1 C 10 0 0', '2 1 2 O 20 0 0') +
    frame(1, '1 1 1 C 11 0 0', '3 1 3 N 31 0 0') +
    frame(2, '1 1 1 C 12 0 0', '3 1 3 N 32 0 0', '4 1 4 S 42 0 0');
  const data = await plugin.builders.data.rawData({ data: dump, label: 'group.lammpstrj' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'lammps_traj_data');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const component = await plugin.builders.structure.tryCreateComponentFromExpression(
    structure,
    MolScriptBuilder.struct.generator.all(),
    'all',
  );

  /** The element and x of each atom shown */
  const shown = (ref: string) => {
    const s = plugin.state.data.cells.get(ref)!.obj!.data as Structure;
    const { type_symbol } = s.model.atomicHierarchy.atoms;
    return s.units.flatMap((u) => Array.from(u.elements, (e) => [type_symbol.value(e), u.conformation.x(e)]));
  };
  const expected = [
    [
      ['C', 10],
      ['O', 20],
    ],
    [
      ['C', 11],
      ['N', 31],
    ],
    [
      ['C', 12],
      ['N', 32],
      ['S', 42],
    ],
  ];
  for (const modelIndex of [0, 1, 2, 1, 0]) {
    await plugin
      .build()
      .to(model.ref)
      .update(ModelFromTrajectory, (old) => ({ ...old, modelIndex }))
      .commit();
    expect(shown(structure.ref)).toEqual(expected[modelIndex]);
    expect(shown(component!.ref)).toEqual(expected[modelIndex]);
  }
});
