/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pure helpers on the nodes of a layout (shell §2), below the index and the invariants that both use. Split from `layout.ts`, which re-exports it all.

import { type LayoutNode, type WindowNode } from './layout-types.js';

export function stacked0(windows: readonly WindowNode[]): WindowNode[] {
  return [...windows].sort((a, b) => a.z - b.z);
}

/** Whether a node holds a level's leaf (the main area, or the app's content in the main area's region). */
export function containsLeaf(n: LayoutNode, leaf: 'main' | 'content'): boolean {
  if (n.kind === leaf) return true;
  return n.kind === 'split' && n.children.some((c) => containsLeaf(c, leaf));
}

export function isGridShape(dir: 'row' | 'column', children: readonly LayoutNode[]): boolean {
  const first = children[0];
  if (children.length < 2 || first?.kind !== 'split' || first.dir === dir) return false;
  const n = first.children.length;
  return children.every((c) => c.kind === 'split' && c.dir !== dir && c.children.length === n);
}
