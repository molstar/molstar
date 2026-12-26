/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 */

import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { UnitStyles } from '@molstar/io/reader/lammps/schema';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import { coordinatesFromLammpsTrajectory } from '@molstar/model/formats/structure/lammps-trajectory';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { CoordinatesFormatCategory } from './category.js';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

export { CoordinatesFromLammpstraj };
type CoordinatesFromLammpstraj = typeof CoordinatesFromLammpstraj;
const CoordinatesFromLammpstraj = PluginStateTransform.BuiltIn({
  name: 'coordinates-from-lammpstraj',
  display: { name: 'Parse LAMMPSTRAJ', description: 'Parse LAMMPSTRAJ data.' },
  from: [SO.Data.String, SO.Data.Binary, SO.Data.Response],
  to: SO.Molecule.Coordinates,
  params: {
    unitsStyle: PD.Select('real', PD.arrayToOptions(UnitStyles), {
      description: 'The units of the run, where the dump does not state them',
    }),
  },
})({
  apply({ a, params }) {
    return Task.create('Parse LAMMPSTRAJ', async (ctx) => {
      const parsed = await parseLammpsTrajectory(SO.Data.readBytes(a)).runInContext(ctx);
      if (parsed.isError) throw new Error(parsed.message);
      const coordinates = await coordinatesFromLammpsTrajectory(parsed.result, params.unitsStyle).runInContext(ctx);
      return new SO.Molecule.Coordinates(coordinates, { label: a.label, description: 'Coordinates' });
    });
  },
});

export { LammpsTrajectoryProvider };
const LammpsTrajectoryProvider = DataFormatProvider({
  name: 'lammpstrj',
  label: 'LAMMPSTRAJ',
  description: 'LAMMPSTRAJ',
  category: CoordinatesFormatCategory,
  stringExtensions: ['lammpstrj'],
  transformers: [CoordinatesFromLammpstraj],
  parse: (plugin, data) => {
    const coordinates = plugin.state.data.build().to(data).apply(CoordinatesFromLammpstraj);

    return coordinates.commit();
  },
});

type LammpsTrajectoryProvider = typeof LammpsTrajectoryProvider;

/** The LammpsTrajectory data format. */
export const LammpsTrajectory: PluginRegistryEntry = {
  formats: [LammpsTrajectoryProvider],
};
