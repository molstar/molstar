/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's reader
// (`KINFormatProvider`: the parse, a visibility controller per kinemage, their shapes), undone with the part; a file
// with no kinemage fails the load (v5's reader warns and succeeds with nothing). Imported only by the stub's `load`.

import { StateObjectRef } from '@molstar/core/state';
import { DataFormatProvider } from '@molstar/plugin/state/formats/provider';
import type { StructExtension } from '@molstar/struct-plugin';
import {
  KINFormatProvider,
  KinemageShapeLinesProvider,
  KinemageShapeMeshProvider,
  KinemageShapePointsProvider,
  KinemageShapeSpheresProvider,
  KinemageVisibilityController,
  ParseKinemage,
  SelectKinemage,
} from '../model.js';
import type { KinemageData } from '../prop.js';
import { KinemageId, KinFormatInfo } from './types.js';

/** v5's reader, whose parse fails on a file with no kinemage (v5's returns nothing: an empty success). */
const KinReader = DataFormatProvider({
  ...KINFormatProvider,
  parse: async (plugin, data) => {
    const parsed = await KINFormatProvider.parse(plugin, data);
    // v5's parser makes a kinemage of any text (each line it cannot read a console line): one without a list is none
    const kins = plugin.state.data.selectQ((q) =>
      q
        .byRef(StateObjectRef.resolveRef(data)!)
        .subtree()
        .filter((c) => c.transform.transformer === ParseKinemage),
    );
    const lists = kins
      .flatMap((c) => (c.obj?.data as KinemageData | undefined)?.kinemages ?? [])
      .reduce((n, k) => n + k.dotLists.length + k.vectorLists.length + k.ballLists.length + k.ribbonLists.length, 0);
    if (!parsed?.visControllers?.length || !lists) throw new Error('The file holds no kinemage (no list to draw)');
    return parsed;
  },
});

/** Kinemage, loaded: what the stub (`Kinemage`) declares. */
export const KinemageLoaded: StructExtension = {
  id: KinemageId,
  title: 'Kinemage',
  formats: [KinFormatInfo],
  engineHook({ registrar }) {
    registrar.registryEntry({ formats: [KinReader] });
  },
  session: {
    transformers: [
      ParseKinemage,
      SelectKinemage,
      KinemageVisibilityController,
      KinemageShapePointsProvider,
      KinemageShapeLinesProvider,
      KinemageShapeMeshProvider,
      KinemageShapeSpheresProvider,
    ] as never[],
  },
};
