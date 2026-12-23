/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The middle cut (styles §10), a module of its own: the measure and its fonts load with the few that use it, not with
// every row.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import {
  cancelFrameCallback,
  type ElementProps,
  type MaybeReactive,
  observeResize,
  on,
  onCleanup,
  requestFrameCallback,
  setAttr,
  setText,
  watch,
} from '../../dom/index.js';
import { held } from '../../state.js';
import { charactersOf } from '../../styles/cut.js';
import { forgetWidths, measureText, measureTextOnce, type TypeSize } from '../../styles/measure.js';
import { classes } from './_generated/cut-text.module.css.js';

/** The room (px) a middle cut leaves unused: the measure and the browser's drawing may differ by a pixel or so. */
export const CutSlack = 2;

/**
 * `text` cut in its middle to fit `width` px at a type size (styles §10, A middle cut): the longest head and tail that
 * fit around "…" (measured, `measureText`), the head kept whole up to `keep` characters before the tail takes any, then
 * the two in turn; the text whole when it fits. Characters are a person's (`charactersOf`: marks and an emoji's parts
 * stay together). Measured in the theme `at` sits in.
 */
export function cutMiddle(text: string, width: number, size: TypeSize = 'sm', keep = 0, at?: Element): string {
  // its box follows its whole text: a box as wide as the text, within half the slack, holds it whole
  if (measureText(text, size, at) <= width + CutSlack / 2) return text;
  const room = width - CutSlack;
  const chars = charactersOf(text);
  const cut = (n: number) => {
    const head = Math.max(Math.ceil(n / 2), Math.min(keep, n));
    return `${chars.slice(0, head).join('')}…${chars.slice(chars.length - (n - head)).join('')}`;
  };
  // the most characters kept whose cut fits: its width grows with them (the head and the tail never shrink); each
  // candidate measured once, uncached (it would only crowd the cache)
  let lo = 0;
  let hi = chars.length - 1;
  while (lo < hi) {
    const mid = (lo + hi + 1) >> 1;
    if (measureTextOnce(cut(mid), size, at) <= room) lo = mid;
    else hi = mid - 1;
  }
  return cut(lo);
}

export interface CutMiddleProps extends Omit<ElementProps<HTMLSpanElement>, 'class' | 'children' | 'part'> {
  text: MaybeReactive<string | number | undefined>;
  /** This many characters of its head stay whole (a count, a name's start); default 0. */
  keep?: MaybeReactive<number>;
  /** Its type size (`measureText`'s), as its styles draw it; default `sm`. */
  size?: TypeSize;
  /** The width it has (px), when its host knows it; default its own box's, read once a resize and at most once a frame. */
  width?: ReadonlyState<number>;
  /** Its whole text is a part of its host's tip (`data-tip-part`); default its own (`data-tip-overflow`). */
  part?: boolean;
  class?: string;
}

/**
 * One line of text that is whole where it fits and else keeps both its ends (a count and its kind, a file's extension:
 * styles §10, A middle cut): measured once a settled width. Every other text is a `CutText`.
 */
export function CutMiddle(props: CutMiddleProps) {
  const { text, keep: keeps, size, width: known, part, class: cls, ...rest } = props;
  const now = held<string | number | undefined>(text, '');
  const whole = document.createTextNode('');
  const el = (
    <span
      {...rest}
      class={cls ? `${classes.cut} ${cls}` : classes.cut}
      data-tip-overflow={part ? undefined : ''}
      data-tip-part={part ? '' : undefined}
    >
      <span class={classes.whole}>{whole}</span>
    </span>
  ) as HTMLElement;
  const keep = held(keeps, 0);
  let width = known;
  if (!width) {
    // its box's width, settled: a resize frame's last, at most once a frame (a splitter's drag resizes every frame),
    // and not again for a change within the slack
    const own = new State(0);
    let next = 0;
    let pending = 0;
    onCleanup(() => cancelFrameCallback(pending));
    observeResize(el, (entries) => {
      next = entries[entries.length - 1]?.contentRect.width ?? next;
      if (!pending)
        pending = requestFrameCallback(() => {
          pending = 0;
          if (Math.abs(next - own.value) >= CutSlack / 2) own.set(next);
        });
    });
    width = own;
  }
  const room = width;
  // a font that came after the measure: the widths were another's
  const fonts = new State(0);
  if (document.fonts)
    on(document.fonts, 'loadingdone', () => {
      forgetWidths();
      fonts.set(fonts.value + 1);
    });
  watch([now, room, keep, fonts], () => {
    const t = String(now.value ?? '');
    setText(whole, t);
    const drawn = room.value > 0 ? cutMiddle(t, room.value, size, keep.value, el) : t;
    setAttr(el, 'data-cut', drawn === t ? false : drawn);
  });
  return el;
}
