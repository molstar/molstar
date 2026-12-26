/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { drag, effect, observeResize, on, setAttr } from '../../dom/index.js';
import { classes } from './_generated/view-split.module.css.js';

// A module of its own: only a view that splits loads it, so an app's start does not carry it.

/** A key press's step (px), and with Shift. */
const Step = 16;
const BigStep = 64;

export interface ViewSplitProps {
  /** The part above: the share of the room the part below leaves. */
  readonly top: Node;
  /** The part below: its share of the room the person's (`size`), else `ratio`. */
  readonly bottom: Node;
  /** The part below's share of the room (0–1) as kept; undefined: `ratio`. */
  readonly size: ReadonlyState<number | undefined>;
  /** The person moved the divider (a drag's release, a key): the part below's new share, for the app to keep. */
  onResize(share: number): void;
  /** The divider's accessible name ("Resize the log"). */
  readonly label: string;
  /** The part below's share until the person moves the divider (0.5: half the room each). */
  readonly ratio?: number;
  /** The least either part is (px; 64). */
  readonly min?: number;
  /** While true the part above has all the room, with no divider: what the part below shows is in another place. */
  readonly alone?: ReadonlyState<boolean>;
  readonly class?: string;
}

/**
 * Two parts of a view stacked, a divider the person moves between them (styles §8.4): **one ratio of the room** (the part below `size`, else `ratio`, half until moved), each
 * part its share whatever it shows (each scrolls inside its part), so folding or opening what one holds never moves the
 * divider, and a resized panel keeps the ratio. Each part is at least `min` px (a share shown clamped where the panel is
 * short, again as it resizes, and back as it grows). The divider is a focusable `separator` (`aria-valuenow`, `-min`,
 * `-max`: the part below's share in percent and its bounds, from the start): a drag moves it, ArrowUp and ArrowDown by
 * 16 px (64 with Shift), Home and End to its least and most; each release or key tells `onResize` the share, so the app
 * keeps it (written once a drag, not per move). Fills its parent (a flex column); each part a size container (a list in
 * it capped by its height: `listHeight`).
 */
export function ViewSplit(props: ViewSplitProps): HTMLElement {
  const min = props.min ?? 64;
  const ratio = props.ratio ?? 0.5;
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
  divider.tabIndex = 0;
  const bottom = document.createElement('div');
  bottom.className = classes.bottom;
  bottom.setAttribute('data-view-part', 'fill');
  bottom.append(props.bottom);
  root.append(top, divider, bottom);

  /** The room the parts share (px; unmeasured: none). */
  const room = () => {
    const r = root.getBoundingClientRect().height - divider.getBoundingClientRect().height;
    return r > 0 ? r : undefined;
  };
  /** The part below's least and most share: what leaves each part `min` (half the room when short; unmeasured: all). */
  const bounds = (): [number, number] => {
    const r = room();
    if (r === undefined) return [0, 1];
    // a panel shorter than two leasts: split evenly, neither part at 0 px
    const least = Math.min(min, r / 2) / r;
    return [least, 1 - least];
  };
  /** Within the bounds, to a thousandth (a kept share stays a short number). */
  const clamp = (share: number) => {
    const [lo, hi] = bounds();
    return Math.round(Math.min(hi, Math.max(lo, share)) * 1000) / 1000;
  };
  const pct = (share: number) => String(Math.round(share * 100));
  /** Shown at `share` clamped to the panel, so both parts keep `min`; undefined: `ratio`. The separator says it. */
  const show = (share: number | undefined) => {
    const at = clamp(share ?? ratio);
    // one ratio of the room (basis zero, the shares their grow factors): what a part shows never moves the divider
    // alone, all of it: a grow factor under 1 leaves the rest empty
    top.style.flexGrow = props.alone?.value ? '1' : String(1 - at);
    bottom.style.flexGrow = String(at);
    const [lo, hi] = bounds();
    setAttr(divider, 'aria-valuemin', pct(lo));
    setAttr(divider, 'aria-valuemax', pct(hi));
    setAttr(divider, 'aria-valuenow', pct(at));
  };
  /**
   * What is shown when it is not the kept share yet: a drag's (while it moves) and a release's (until the app's keep
   * comes back). Why: a resize then re-showed the kept share, and the divider snapped back under the person's hand
   * ("trying to resize the inspect panel often snaps back", the author, 2026-12-02).
   */
  let held: number | undefined;
  effect(props.size, (size) => {
    held = undefined;
    show(size);
  });
  if (props.alone)
    effect(props.alone, (is) => {
      root.toggleAttribute('data-alone', is);
      show(held ?? props.size.value);
    });
  // the panel resized: the share clamped again (it comes back as the panel grows)
  observeResize(root, () => show(held ?? props.size.value));
  const current = () => clamp(held ?? props.size.value ?? ratio);
  const commit = (share: number) => {
    const next = clamp(share);
    held = next;
    show(next);
    props.onResize(next);
  };
  /** `px` of the room as a share (unmeasured: none). */
  const share = (px: number) => {
    const r = room();
    return r === undefined ? 0 : px / r;
  };

  on<KeyboardEvent>(divider, 'keydown', (e) => {
    let next: number | undefined;
    if (e.key === 'ArrowUp' || e.key === 'ArrowDown')
      next = current() + (e.key === 'ArrowUp' ? 1 : -1) * share(e.shiftKey ? BigStep : Step);
    // Home: the part below at its least; End: at its most (the separator's own keys)
    else if (e.key === 'Home') next = bounds()[0];
    else if (e.key === 'End') next = bounds()[1];
    if (next === undefined) return;
    e.preventDefault();
    commit(next);
  });
  drag<{ from: number; px: number; size: number; last: number }>(divider, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      e.preventDefault();
      divider.setAttribute('data-dragging', '');
      const size = current();
      return { from: e.clientY, px: size * (room() ?? 0), size, last: size };
    },
    move: (e, s) => {
      // up grows the part below
      s.last = clamp(share(s.px - (e.clientY - s.from)));
      held = s.last;
      show(s.last);
    },
    // where the divider was let go, also when the release came as a cancel (a capture lost, a release the browser sent
    // elsewhere): the person saw it there, so it stays (never back under their hand)
    end: (s) => {
      divider.removeAttribute('data-dragging');
      if (s.last !== s.size) commit(s.last);
      else {
        held = undefined;
        show(props.size.value);
      }
    },
  });
  return root;
}
