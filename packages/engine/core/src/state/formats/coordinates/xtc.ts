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
import { parseXtc } from '@molstar/io/reader/xtc/parser';
import { coordinatesFromXtc } from '@molstar/model/formats/structure/xtc';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { CoordinatesFormatCategory } from './category.js';
import type { PluginContext } from '@molstar/engine/context';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

export { CoordinatesFromXtc };
type CoordinatesFromXtc = typeof CoordinatesFromXtc;
const CoordinatesFromXtc = PluginStateTransform.BuiltIn({
  name: 'coordinates-from-xtc',
  display: { name: 'Parse XTC', description: 'Parse XTC binary data.' },
  from: [SO.Data.Binary, SO.Data.Response],
  to: SO.Molecule.Coordinates,
})({
  apply({ a }, plugin: PluginContext) {
    return Task.create('Parse XTC', async (ctx) => {
      const parsed = await parseXtc(SO.Data.readBytes(a)).runInContext(ctx);
      if (parsed.isError) throw new Error(parsed.message);
      for (const warning of parsed.warnings) plugin.log.warn(`${a.label}: ${warning}`);
      const coordinates = await coordinatesFromXtc(parsed.result).runInContext(ctx);
      return new SO.Molecule.Coordinates(coordinates, { label: a.label, description: 'Coordinates' });
    });
  },
});

export { XtcProvider };
const XtcProvider = DataFormatProvider({
  name: 'xtc',
  label: 'XTC',
  description: 'XTC',
  category: CoordinatesFormatCategory,
  binaryExtensions: ['xtc'],
  transformers: [CoordinatesFromXtc],
  parse: (plugin, data) => {
    const coordinates = plugin.state.data.build().to(data).apply(CoordinatesFromXtc);

    return coordinates.commit();
  },
});

type XtcProvider = typeof XtcProvider;

/** The Xtc data format. */
export const Xtc: PluginRegistryEntry = {
  formats: [XtcProvider],
};
