/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The tree rows drawn under `row` (deeper, before the next row at its level or above): none for a data row. */
export function rowsUnder(tree: HTMLElement, row: HTMLElement): HTMLElement[] {
  const items = [...tree.querySelectorAll<HTMLElement>('[role="treeitem"]')];
  const level = (r: HTMLElement) => Number(r.getAttribute('aria-level'));
  const after = items.slice(items.indexOf(row) + 1);
  const end = after.findIndex((r) => level(r) <= level(row));
  return end < 0 ? after : after.slice(0, end);
}
