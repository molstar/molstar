/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, sections): Home's "Tunnels"
// section, and the inspector's "Charges" for a structure whose file carries partial charges (its `when`, the scene's
// facts: nothing loaded to ask); each view a chunk loaded when its section first shows, the commands the plugin
// part's (lazy).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { SceneNode, StructPlugin } from '@molstar/struct-plugin';
import type { LazyStructViewerExtension, SectionOn } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { ChargesSectionId, carriesCharges, SbNcbrId, structureOfNode, TunnelsSectionId } from './struct/types.js';

export { ChargesSectionId, TunnelsSectionId };

/** Whether a structure's file carries charges, one state a structure (the section's `when` follows it while it lives). */
const Charged = new WeakMap<StructPlugin, Map<string, ReadonlyState<boolean>>>();
function charged(on: SectionOn): boolean | ReadonlyState<boolean> {
  const structure = structureOfNode(on.plugin, on.subject as SceneNode | undefined);
  if (!structure) return false;
  let byRef = Charged.get(on.plugin);
  if (!byRef) Charged.set(on.plugin, (byRef = new Map()));
  let s = byRef.get(structure);
  if (!s) {
    s = derive(on.plugin.models.scene.facts(structure), (f) => f !== 'pending' && carriesCharges(f.categories ?? []));
    byRef.set(structure, s);
  }
  return s;
}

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
      {
        place: 'inspector-section',
        id: ChargesSectionId,
        label: 'Charges',
        when: charged,
        view: chunkView(
          () => import('./struct/charges-section.js').then((m) => m.ChargesSection),
          'The Charges section',
        ),
      },
    ],
  },
  load: async () => ({ id: SbNcbrId, places: [] }),
};
