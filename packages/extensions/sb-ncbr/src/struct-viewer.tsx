/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Home import section): Home's
// "Tunnels" section, its view a chunk loaded when the section first shows; its command the plugin part's (lazy).

import type { LazyStructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { SbNcbrId, TunnelsSectionId } from './struct/types.js';

export { TunnelsSectionId };

/** SB NCBR's viewer part: compose it in the viewer spec's `extensions` (its plugin part is `SbNcbr`). */
export const SbNcbrViews: LazyStructViewerExtension = {
  id: SbNcbrId,
  stub: {
    places: [
      {
        place: 'home-import',
        id: TunnelsSectionId,
        label: 'Tunnels',
        view: chunkView(() => import('./struct/section.js').then((m) => m.TunnelsSection), 'The Tunnels section'),
      },
    ],
  },
  load: async () => ({ id: SbNcbrId, places: [] }),
};
