/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type MaybeReactive, observeResize, setAttr, setText, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { measureText, type TextToken } from '../../styles/measure.js';
import { classes } from './_generated/cut-text.module.css.js';

/** The room (px) a middle cut leaves unused: the measure and the browser's drawing may differ by a pixel or so. */
export const CutSlack = 2;

/**
 * `text` cut in its middle to fit `width` px at a type size (styles §10, A middle cut): the longest head and tail that
 * fit around "…" (measured, `measureText`), the head kept whole up to `keep` characters before the tail takes any, then
 * the two in turn; the text whole when it fits. Characters are code points (a pair is never split).
 */
export function cutMiddle(text: string, width: number, token: TextToken = 'sm', keep = 0): string {
  const room = width - CutSlack;
  if (measureText(text, token) <= room) return text;
  const chars = [...text];
  const at = (n: number) => {
    const head = Math.max(Math.ceil(n / 2), Math.min(keep, n));
    return `${chars.slice(0, head).join('')}…${chars.slice(chars.length - (n - head)).join('')}`;
  };
  // the most characters kept whose cut fits: its width grows with them (the head and the tail never shrink)
  let lo = 0;
  let hi = chars.length - 1;
  while (lo < hi) {
    const mid = (lo + hi + 1) >> 1;
    if (measureText(at(mid), token) <= room) lo = mid;
    else hi = mid - 1;
  }
  return at(lo);
}

export interface CutTextProps {
  text: MaybeReactive<string>;
  /** `end` (default): CSS's ellipsis; `middle`: measured, its head and its tail kept. */
  cut?: 'end' | 'middle';
  /** A middle cut keeps this many characters of its head whole (a count, a name's start); default 0. */
  keep?: MaybeReactive<number>;
  /** Its type size (`measureText`'s), as its styles draw it; default `sm`. */
  token?: TextToken;
  /** The width it has (px), when its host knows it; default its own box's, measured once a resize. */
  width?: ReadonlyState<number>;
  /**
   * Its whole text is a part of its host's tip (`data-tip-part`, inside a `data-tip`: said with the host's title while
   * cut); default its own (`data-tip-overflow`).
   */
  part?: boolean;
  class?: string;
}

/**
 * Text cut to its box (styles §10, cut text and A middle cut): at its end by CSS, or in its middle by measure. The whole
 * text is always its own (a reader's, and the tip's while cut: `data-tip-overflow`); a middle cut draws its cut over it
 * (`data-cut`, generated content no reader reads). Its box's width follows its whole text, so its cut never sizes it.
 */
export function CutText(props: CutTextProps) {
  const text = held(props.text, '');
  const whole = document.createTextNode('');
  const el = (
    <span
      class={props.class ? `${classes.cut} ${props.class}` : classes.cut}
      data-tip-overflow={props.part ? undefined : ''}
      data-tip-part={props.part ? '' : undefined}
    >
      <span class={classes.whole}>{whole}</span>
    </span>
  ) as HTMLElement;
  if (props.cut !== 'middle') {
    watch([text], () => setText(whole, text.value));
    return el;
  }
  const keep = held(props.keep, 0);
  let width = props.width;
  if (!width) {
    const own = new State(0);
    observeResize(el, (entries) => {
      const r = entries[entries.length - 1]?.contentRect;
      if (r) own.set(r.width);
    });
    width = own;
  }
  const room = width;
  watch([text, room, keep], () => {
    const t = text.value;
    setText(whole, t);
    const cut = room.value > 0 ? cutMiddle(t, room.value, props.token, keep.value) : t;
    setAttr(el, 'data-cut', cut === t ? false : cut);
  });
  return el;
}
