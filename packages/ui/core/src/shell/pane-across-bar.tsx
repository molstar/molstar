/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { drag, frameState, on, onCleanup, setAttr, watch } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import type { ShellModel } from './shell-model.js';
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

/**
 * A pane's bar at its free end across its side (shell §2.1, A pane as long as its content), shown while it fits: a drag
 * or the arrows (16 px, 64 with Shift) keep a length, one undo step; a double-click fits it again.
 */
export function AcrossBar(props: { shell: ShellModel; id: string }) {
  const { shell, id } = props;
  const axis = (el: Element) => (el.closest('[data-node]') as HTMLElement | null)?.dataset.across;
  const length = (el: Element) => {
    const r = (el.closest('[data-node]') as HTMLElement).getBoundingClientRect();
    return axis(el) === 'width' ? r.width : r.height;
  };
  const el = (
    <div
      class={classes.acrossBar}
      data-across-bar=""
      hidden
      role="separator"
      tabIndex={0}
      aria-label={shell.labels.resize}
      aria-valuenow="0"
      onFocus={() => setAttr(el, 'aria-valuenow', String(Math.round(length(el))))}
      onKeyDown={(e: KeyboardEvent) => {
        const keys = axis(el) === 'width' ? ['ArrowLeft', 'ArrowRight'] : ['ArrowUp', 'ArrowDown'];
        const i = keys.indexOf(e.key);
        if (i < 0) return;
        e.preventDefault();
        shell.resizeAcross(id, length(el) + (i === 0 ? -1 : 1) * (e.shiftKey ? 64 : 16), { by: 'person' });
      }}
    />
  ) as HTMLElement;
  on(el, 'dblclick', () => shell.resizeAcross(id, undefined, { by: 'person' }));
  const next = frameState(0);
  watch([next], () => {
    if (next.value > 0) shell.resizeAcross(id, next.value, { by: 'person' });
  });
  // the drag is one act of the person's: one undo step, at its end (docking L2)
  let act: (() => void) | undefined;
  onCleanup(() => act?.());
  drag(el, {
    start: (e) => {
      e.preventDefault();
      act = shell.layoutStep();
      const across = axis(el) === 'width' ? 'x' : 'y';
      return { across, from: across === 'x' ? e.clientX : e.clientY, size: length(el) };
    },
    move: (e, s) => next.offer(s.size + (s.across === 'x' ? e.clientX : e.clientY) - s.from),
    end: () => {
      if (next.latest > 0) shell.resizeAcross(id, next.latest, { by: 'person' });
      act?.();
      act = undefined;
    },
  });
  return el;
}
