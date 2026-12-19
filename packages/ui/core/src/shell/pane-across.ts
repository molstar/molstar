/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pane as long as its content across its side (shell §2.1): which panes fit, read from the layout. Pure.

import { layoutIndex } from './layout-index.js';
import { containsLeaf } from './layout-tree.js';
import type { ShellLayout } from './layout-types.js';

/**
 * The axis a pane of the region fits its content along (shell §2.1, A pane as long as its content): `height` for a pane
 * at the content's left or right, `width` at its top or bottom; none for a group outside the region, one that shares
 * its side with another pane (its split holds no content), a grid's cell, or while a pane is maximized. Whether its view
 * asks (`region.across`) is the caller's.
 */
export function acrossAxis(layout: ShellLayout, groupId: string, maximized?: string): 'height' | 'width' | undefined {
  if (maximized !== undefined) return undefined;
  const ix = layoutIndex(layout);
  if (!ix.regionGroups.has(groupId)) return undefined;
  const parent = ix.parents.get(groupId);
  if (parent?.kind !== 'split' || parent.grid || !containsLeaf(parent, 'content')) return undefined;
  return parent.dir === 'row' ? 'height' : 'width';
}
