/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * Finds `el`, in a tree's row or the row itself: itself while it is in the document, else `part` of the row of the same key
 * (a tree makes a row again as its node changes, tree §1). For what is open by it: its menu stays by the new one.
 */
export function inSameRow(el: HTMLElement, part: string): () => HTMLElement | undefined {
  const row = el.closest<HTMLElement>('[data-tree-key]');
  const tree = row?.closest('[role="tree"]');
  return () => {
    if (el.isConnected || !tree) return el;
    const now = [...tree.querySelectorAll<HTMLElement>('[data-tree-key]')].find(
      (r) => r.dataset.treeKey === row!.dataset.treeKey,
    );
    return now?.matches(part) ? now : (now?.querySelector<HTMLElement>(part) ?? undefined);
  };
}
