/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Zenodo's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Home import section): Home's
// "Zenodo" section, its view a chunk loaded when the section first shows; its commands the plugin part's (lazy).

import type { LazyStructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { ZenodoId, ZenodoSectionId } from './struct/types.js';

export { ZenodoSectionId };

/** Zenodo's viewer part: compose it in the viewer spec's `extensions` (its plugin part is `Zenodo`). */
export const ZenodoViews: LazyStructViewerExtension = {
  id: ZenodoId,
  stub: {
    places: [
      {
        place: 'home-import',
        id: ZenodoSectionId,
        label: 'Load from Zenodo',
        view: chunkView(() => import('./struct/section.js').then((m) => m.ZenodoSection), 'The Zenodo section'),
      },
    ],
  },
  load: async () => ({ id: ZenodoId, places: [] }),
};
