/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a click on a Scene row picks (viewer › Scene › Picking): the tree's `pick` and the view's wait for a
// double-click (`unpicks`) read one rule.

import type { Ref } from '@molstar/struct-plugin';
import { isPickedGroup } from '../trajectory/frame-rows.js';
import { FocusKey } from './scene-focus.js';
import type { SceneRow } from './scene-tree.js';

/** How long a click on the picked row waits for a double-click's second click before it unpicks. */
export const DoubleClickMs = 300;

/** The node a click on a row picks (a list's frame row: its list, the playback in its inspector), none for the rest. */
export function pickedOf(row: SceneRow): Ref | undefined {
  if (row.type === 'node') return row.id;
  // the focused row and a recent one: a click picks only (viewer › Scene › Focus)
  if (row.type === 'focus' && row.focus === 'current') return FocusKey;
  if (row.type === 'focus' && row.recent) return row.key;
  if (row.type === 'density' || row.type === 'place') return row.key;
  if (row.type === 'group' && isPickedGroup(row.group)) return row.key;
  if (row.type === 'group' && row.group === 'frames') return row.structure;
  return undefined;
}
