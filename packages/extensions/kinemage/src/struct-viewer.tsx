/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places, Layout: a conditional tab): lazy.
// The stub holds the rail tab "Kinemage", on the rail while a kinemage is loaded (its `when` reads the plugin part's
// model once that is in: no extension code here); the panel is a chunk (`struct/panel-view.tsx`) loaded at its first
// open. A separate entry (`./struct-viewer`): no v5 module imports it.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { LazyStructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { KinemageId, type KinemageModel, KinemageTabId } from './struct/types.js';

export { KinemageTabId };

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadKinemagePanel = () => import('./struct/panel-view.js');

const Loaded = new WeakMap<object, ReadonlyState<boolean>>();

/**
 * Whether a kinemage is loaded: false until the plugin part is in (nothing is loaded before), then its model's list
 * followed. One state a plugin, kept with it.
 */
export function kinemageLoaded(plugin: StructPlugin): ReadonlyState<boolean> {
  let s = Loaded.get(plugin);
  if (s) return s;
  const out = new State(false);
  let model: KinemageModel | undefined;
  const follow = () => {
    if (model) return;
    model = (plugin.models.ext as unknown as Record<string, KinemageModel | undefined>)[KinemageId];
    if (!model) return;
    const set = (list: readonly unknown[]) => out.set(list.length > 0);
    set(model.kinemages.value);
    model.kinemages.subscribe(set);
  };
  follow();
  if (!model) plugin.extensions.list.subscribe(follow);
  Loaded.set(plugin, (s = out));
  return s;
}

/** Kinemage's viewer part, lazy: compose it in the viewer spec's `extensions` (its plugin part is `Kinemage`). */
export const KinemageViews: LazyStructViewerExtension = {
  id: KinemageId,
  stub: {
    places: [
      {
        place: 'rail-tab',
        id: KinemageTabId,
        label: 'Kinemage',
        icon: 'shapes',
        fill: true,
        when: (viewer) => kinemageLoaded(viewer.plugin),
        view: chunkView(() => loadKinemagePanel().then((m) => m.KinemagePanel), 'The Kinemage panel'),
      },
    ],
  },
  load: async () => ({ id: KinemageId, places: [] }),
};
