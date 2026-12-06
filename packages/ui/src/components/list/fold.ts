/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A fold that plays (list §1): where it plays, its timing, its animations. The list decides when; this is the motion.

import { milliseconds } from '../../styles/transitions.js';
import type { ListLayout } from './list-layout.js';

/** A fold's duration and easing. */
export interface FoldTiming {
  readonly duration: number;
  readonly easing: string;
}

/**
 * A fold's timing from the list's tokens (styles §7.1): opening enters (`--msui-motion-base`, `--msui-ease`), closing
 * exits (`--msui-motion-fast`, `--msui-ease-in`); without the tokens (no styles), the defaults.
 */
export function foldTiming(el: Element, open: boolean): FoldTiming {
  const style = typeof getComputedStyle === 'function' ? getComputedStyle(el) : undefined;
  const token = (name: string) => style?.getPropertyValue(name).trim() ?? '';
  const d = token(open ? '--msui-motion-base' : '--msui-motion-fast');
  return {
    duration: d ? milliseconds(d) : open ? 200 : 100,
    easing: token(open ? '--msui-ease' : '--msui-ease-in') || (open ? 'ease-out' : 'ease-in'),
  };
}

/** A fold's reach: how far its rows move (px), and its timing. */
export interface FoldReach {
  readonly L: number;
  readonly t: FoldTiming;
}

/**
 * Where a fold of group `g` plays: the motion on (Web Animations, a duration), its head on screen in the view `[top,
 * top + view)`; its rows move their block's height, or to the view's bottom when taller. None when nothing plays.
 */
export function foldReach(
  el: Element,
  layout: ListLayout,
  g: number,
  open: boolean,
  top: number,
  view: number,
  headH: number,
): FoldReach | undefined {
  if (typeof el.animate !== 'function') return undefined;
  const t = foldTiming(el, open);
  if (!t.duration) return undefined;
  const bottom = top + view;
  const y = layout.offsets[layout.heads[g]];
  if (y < top || y >= bottom) return undefined;
  const end = g + 1 < layout.groups ? layout.offsets[layout.heads[g + 1]] : layout.total;
  const L = Math.min(end - y - headH, bottom - y - headH);
  return L > 0 ? { L, t } : undefined;
}

/**
 * The fold's animations: the group's rows out from under its head (opening) or back under it (closing) in their clip,
 * the boxes below the same distance; the first one's end is the fold's.
 */
export function playFold(
  rows: HTMLElement,
  below: readonly HTMLElement[],
  r: FoldReach,
  closing: boolean,
): Animation[] {
  const o: KeyframeAnimationOptions = { duration: r.t.duration, easing: r.t.easing };
  const out = `0 ${-r.L}px`;
  const anims = [
    rows.animate(closing ? [{ translate: '0 0' }, { translate: out }] : [{ translate: out }, { translate: '0 0' }], o),
  ];
  const from = `0 ${closing ? r.L : -r.L}px`;
  for (const el of below) anims.push(el.animate([{ translate: from }, { translate: '0 0' }], o));
  return anims;
}

/** A fold playing (list §1): the group, which way, the animations. */
export interface Fold {
  readonly key: string;
  readonly closing: boolean;
  readonly anims: Animation[];
}
