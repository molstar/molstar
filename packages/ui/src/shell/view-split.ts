/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { drag, effect, observeResize, on, setAttr } from '../dom/index.js';
import { classes } from './_generated/view-split.module.css.js';

// A module of its own (not `view-frame`): only a view that splits loads it, so an app's start does not carry it.

/** A key press's step (px), and with Shift. */
const Step = 16;
const BigStep = 64;

export interface ViewSplitProps {
  /** The part above: takes the room the part below leaves. */
  readonly top: Node;
  /** The part below: its height the person's (`size`), else half the view. */
  readonly bottom: Node;
  /** The part below's height (px) as kept; undefined: half the view. */
  readonly size: ReadonlyState<number | undefined>;
  /** The person moved the divider (a drag's release, a key): the part below's new height, for the app to keep. */
  onResize(px: number): void;
  /** The divider's accessible name ("Resize the log"). */
  readonly label: string;
  /** The least either part is (px; 64). */
  readonly min?: number;
  readonly class?: string;
}

/**
 * Two parts of a view stacked, a divider the person moves between them (styles §8.4, `ViewPart`s with a
 * `ViewDivider` that resizes): the part above takes the rest, the part below is `size` high (half the view until
 * moved), at least `min` each: a kept height from a taller panel is shown clamped, again as the panel resizes, and
 * comes back as it grows. The divider is a focusable `separator` (`aria-valuenow`, `-min`, `-max`: the part below's
 * height and its bounds, from the start): a drag moves it, ArrowUp and ArrowDown by 16 px (64 with Shift), Home and End
 * to its least and most; each release or key tells `onResize`, so the app keeps the height (written once a drag, not per
 * move). Fills its parent (a flex column).
 */
export function ViewSplit(props: ViewSplitProps): HTMLElement {
  const min = props.min ?? 64;
  const root = document.createElement('div');
  root.className = props.class ? `${classes.split} ${props.class}` : classes.split;
  const top = document.createElement('div');
  top.className = classes.top;
  top.setAttribute('data-view-part', 'fill');
  top.append(props.top);
  const divider = document.createElement('div');
  divider.className = classes.divider;
  divider.setAttribute('role', 'separator');
  divider.setAttribute('aria-orientation', 'horizontal');
  divider.setAttribute('aria-label', props.label);
  divider.setAttribute('aria-valuemin', String(min));
  divider.tabIndex = 0;
  const bottom = document.createElement('div');
  bottom.className = classes.bottom;
  bottom.setAttribute('data-view-part', 'fill');
  bottom.append(props.bottom);
  root.append(top, divider, bottom);

  /** The most the part below takes: what leaves the part above `min` (unmeasured: none). */
  const max = () => {
    const room = root.getBoundingClientRect().height - divider.getBoundingClientRect().height;
    return room > 0 ? Math.max(min, room - min) : undefined;
  };
  /** Within the view: at least `min`, at most `max` (unmeasured: as asked). */
  const clamp = (px: number) => {
    const most = max();
    return Math.round(Math.min(most ?? Number.POSITIVE_INFINITY, Math.max(min, px)));
  };
  /**
   * Shown at `px` clamped to the view, so both parts keep `min` (a kept height from a taller panel); undefined: half.
   * The separator's value and bounds always said (`aria-valuenow`: the part below's height as shown).
   */
  const show = (px: number | undefined) => {
    const at = px === undefined ? undefined : clamp(px);
    setAttr(bottom, 'data-sized', at !== undefined);
    bottom.style.height = at === undefined ? '' : `${at}px`;
    const most = max();
    setAttr(divider, 'aria-valuemax', most === undefined ? false : String(most));
    const now = at ?? Math.round(bottom.getBoundingClientRect().height);
    setAttr(divider, 'aria-valuenow', String(now));
  };
  effect(props.size, show);
  // the panel resized: the kept height clamped again (it comes back as the panel grows)
  observeResize(root, () => show(props.size.value));
  const current = () => clamp(props.size.value ?? bottom.getBoundingClientRect().height);
  const commit = (px: number) => {
    const next = clamp(px);
    show(next);
    props.onResize(next);
  };

  on<KeyboardEvent>(divider, 'keydown', (e) => {
    let next: number | undefined;
    if (e.key === 'ArrowUp' || e.key === 'ArrowDown')
      next = current() + (e.key === 'ArrowUp' ? 1 : -1) * (e.shiftKey ? BigStep : Step);
    // Home: the part below at its least; End: at its most (the separator's own keys)
    else if (e.key === 'Home') next = min;
    else if (e.key === 'End') next = max() ?? current();
    if (next === undefined) return;
    e.preventDefault();
    commit(next);
  });
  drag<{ from: number; size: number; last: number }>(divider, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      e.preventDefault();
      divider.setAttribute('data-dragging', '');
      const size = bottom.getBoundingClientRect().height;
      return { from: e.clientY, size, last: size };
    },
    move: (e, s) => {
      // up grows the part below
      s.last = clamp(s.size - (e.clientY - s.from));
      show(s.last);
    },
    end: (s, how) => {
      divider.removeAttribute('data-dragging');
      if (how === 'up' && s.last !== s.size) commit(s.last);
      else show(props.size.value);
    },
  });
  return root;
}
