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
import { parseDcd } from '@molstar/io/reader/dcd/parser';
import { coordinatesFromDcd } from '@molstar/model/formats/structure/dcd';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { CoordinatesFormatCategory } from './category.js';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

export { CoordinatesFromDcd };
type CoordinatesFromDcd = typeof CoordinatesFromDcd;
const CoordinatesFromDcd = PluginStateTransform.BuiltIn({
  name: 'coordinates-from-dcd',
  display: { name: 'Parse DCD', description: 'Parse DCD binary data.' },
  from: [SO.Data.Binary, SO.Data.Response],
  to: SO.Molecule.Coordinates,
})({
  apply({ a }) {
    return Task.create('Parse DCD', async (ctx) => {
      // a copy of a response's bytes: its frames are views of its input
      const parsed = await parseDcd(SO.Data.readBytes(a, { copy: true })).runInContext(ctx);
      if (parsed.isError) throw new Error(parsed.message);
      const coordinates = await coordinatesFromDcd(parsed.result).runInContext(ctx);
      return new SO.Molecule.Coordinates(coordinates, { label: a.label, description: 'Coordinates' });
    });
  },
});

export { DcdProvider };
const DcdProvider = DataFormatProvider({
  name: 'dcd',
  label: 'DCD',
  description: 'DCD',
  category: CoordinatesFormatCategory,
  binaryExtensions: ['dcd'],
  transformers: [CoordinatesFromDcd],
  parse: (plugin, data) => {
    const coordinates = plugin.state.data.build().to(data).apply(CoordinatesFromDcd);

    return coordinates.commit();
  },
});

type DcdProvider = typeof DcdProvider;

/** The Dcd data format. */
export const Dcd: PluginRegistryEntry = {
  formats: [DcdProvider],
};
