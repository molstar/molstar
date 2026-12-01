/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's reader
// (`KINFormatProvider`: the parse, a visibility controller per kinemage, their shapes), undone with the part. Imported
// only by the stub's `load`.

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
import { KinemageId, KinFormatInfo } from './types.js';

/** Kinemage, loaded: what the stub (`Kinemage`) declares. */
export const KinemageLoaded: StructExtension = {
  id: KinemageId,
  title: 'Kinemage',
  formats: [KinFormatInfo],
  engineHook({ registrar }) {
    registrar.registryEntry({ formats: [KINFormatProvider] });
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
