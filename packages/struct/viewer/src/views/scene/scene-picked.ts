/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's picked row, shared with the viewer's other views (viewer › State tree: the page opens at its cell). The pick
// stays Scene's view state (viewer › Scene › Tree): a Scene view shares it while mounted, and nothing is the plugin's.

import type { ReadonlyState } from '@molstar/core/reactive';
import { onCleanup } from '@molstar/ui/dom';

const shared = new WeakMap<object, ReadonlyState<string | undefined>>();

/** Scene's view shares its pick with the viewer's others while its scope lives. */
export function shareScenePicked(viewer: object, picked: ReadonlyState<string | undefined>): void {
  shared.set(viewer, picked);
  onCleanup(() => {
    if (shared.get(viewer) === picked) shared.delete(viewer);
  });
}

/**
 * The cell of the row picked in Scene: its node's ref; a lazy group's row (`<structure>/<group>/<key>`) its
 * structure's; none when nothing is picked or no Scene is mounted.
 */
export function scenePickedCell(viewer: object): string | undefined {
  const id = shared.get(viewer)?.value;
  if (!id) return undefined;
  const slash = id.indexOf('/');
  return slash < 0 ? id : id.slice(0, slash);
}
