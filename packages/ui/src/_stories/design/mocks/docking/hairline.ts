/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { containsMain, type LayoutNode, type ShellLayout, type SplitNode } from '../../../../shell/layout.js';

// A mock (draft: docking Defaults): every docked part draws its hairline on its side toward the main area, whichever
// edge it is at (a left column's on its right, a bottom group's on its top). The shell draws every docked group's on
// its left; the mock writes the side from outside, in the group's own style. The built shell replaces it.

export type HairlineSide = 'left' | 'right' | 'top' | 'bottom';

export interface Hairline {
  /** Its side toward the main area. */
  readonly side: HairlineSide;
  /** Under another group in a column: a hairline above it too (the shell's rule, kept). */
  readonly above: boolean;
}

/** Each docked group's hairline (the docked tree only: the region's panes and the windows draw their own). */
export function hairlines(layout: ShellLayout): Map<string, Hairline> {
  const out = new Map<string, Hairline>();
  const path: { split: SplitNode; index: number }[] = [];
  const walk = (n: LayoutNode) => {
    if (n.kind === 'group') {
      const side = sideOf(path);
      if (side) {
        const parent = path[path.length - 1];
        const above = !!parent && parent.split.dir === 'column' && parent.index > 0 && side !== 'top';
        out.set(n.id, { side, above });
      }
      return;
    }
    if (n.kind !== 'split') return;
    n.children.forEach((c, index) => {
      path.push({ split: n, index });
      walk(c);
      path.pop();
    });
  };
  walk(layout.root);
  return out;
}

/** The side toward the main area: at the innermost split that holds the main area in another child. */
function sideOf(path: readonly { split: SplitNode; index: number }[]): HairlineSide | undefined {
  for (let i = path.length - 1; i >= 0; i--) {
    const { split, index } = path[i];
    const main = split.children.findIndex((c) => containsMain(c));
    if (main < 0 || main === index) continue;
    if (split.dir === 'row') return index < main ? 'right' : 'left';
    return index < main ? 'bottom' : 'top';
  }
  return undefined;
}

const line = 'var(--msui-shell-line, var(--msui-line))';
const inset: Record<HairlineSide, string> = {
  left: `inset 1px 0 0 ${line}`,
  right: `inset -1px 0 0 ${line}`,
  top: `inset 0 1px 0 ${line}`,
  bottom: `inset 0 -1px 0 ${line}`,
};

/** Writes each docked group's hairline side (`data-mock-hairline`) and its box shadow; a group no longer docked loses both. */
export function applyHairlines(root: Element, layout: ShellLayout): void {
  const lines = hairlines(layout);
  for (const el of root.querySelectorAll<HTMLElement>('[data-group]')) {
    const h = lines.get(el.getAttribute('data-group')!);
    if (!h || el.closest('[data-window]')) {
      if (el.hasAttribute('data-mock-hairline')) {
        el.removeAttribute('data-mock-hairline');
        el.style.boxShadow = '';
      }
      continue;
    }
    const shadow = h.above ? `${inset[h.side]}, ${inset.top}` : inset[h.side];
    if (el.getAttribute('data-mock-hairline') === h.side && el.style.boxShadow === shadow) continue;
    el.setAttribute('data-mock-hairline', h.side);
    el.style.boxShadow = shadow;
  }
}
