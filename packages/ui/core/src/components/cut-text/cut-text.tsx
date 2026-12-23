/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import {
  cancelFrameCallback,
  type Child,
  type ElementProps,
  type MaybeReactive,
  observeResize,
  on,
  onCleanup,
  requestFrameCallback,
  setAttr,
  setText,
  toStream,
  watch,
} from '../../dom/index.js';
import { held } from '../../state.js';
import { charactersOf } from '../../styles/cut.js';
import { forgetWidths, measureText, measureTextOnce, type TypeSize } from '../../styles/measure.js';
import { classes } from './_generated/cut-text.module.css.js';
import { writeCutText } from './cut.js';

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

/** A text that is given as words: a string or a number, or a state or stream of them. */
type Words = MaybeReactive<string | number | undefined>;

export interface CutTextProps extends Omit<ElementProps<HTMLSpanElement>, 'class' | 'children' | 'part'> {
  /**
   * The text. A host's own content (elements, an icon among words) is taken as it is and cut by the browser, inside a
   * word: text it wants cut as the rest is a `CutText` of its own in it.
   */
  text: Child;
  /** `end` (default): after a whole word, by the styles alone; `middle`: measured, its head and its tail kept. */
  cut?: 'end' | 'middle';
  /** It trails a name in a `CutLine`: dropped whole before the name is cut, and never cut inside its first word. */
  trails?: MaybeReactive<boolean>;
  /** A middle cut keeps this many characters of its head whole (a count, a name's start); default 0. */
  keep?: MaybeReactive<number>;
  /** A middle cut's type size (`measureText`'s), as its styles draw it; default `sm`. */
  size?: TypeSize;
  /**
   * The width a middle cut has (px), when its host knows it; default its own box's, read once a resize and at most once
   * a frame.
   */
  width?: ReadonlyState<number>;
  /**
   * Its whole text is a part of its host's tip (`data-tip-part`, inside a `data-tip` or a `data-tip-row`: said with the
   * host's words while cut); default its own (`data-tip-overflow`). `none`: its host says it.
   */
  part?: boolean | 'none';
  class?: string;
}

/** Whether a child is words alone (a string, a number, a state of one now): cut as text, not a host's own content. */
export function isWords(text: Child): text is Words {
  if (typeof text === 'string' || typeof text === 'number') return true;
  if (text === null || typeof text !== 'object' || !toStream(text as MaybeReactive<Child>)) return false;
  const now = (text as { readonly value?: unknown }).value;
  return typeof now === 'string' || typeof now === 'number';
}

const written = (text: string | number | undefined) => (text === undefined ? '' : String(text));

/**
 * One line of text that is whole where it fits and else cut one way (styles §10, Cut text): after a whole word, then
 * "…"; a text of one word inside it. The styles do it: no size is read, no resize listened to, and a font that comes
 * late is drawn right. The whole text is always the element's own (a reader's, a copy's, and the tip's while cut).
 * `middle` keeps both ends (a count and its kind, a file's extension): measured once a settled width.
 */
export function CutText(props: CutTextProps) {
  const { text, cut, trails, keep: keeps, size, width: known, part, class: cls, ...rest } = props;
  const words = isWords(text) ? text : undefined;
  const el = (
    <span
      {...rest}
      class={cls ? `${classes.cut} ${cls}` : classes.cut}
      data-tip-overflow={part ? undefined : ''}
      data-tip-part={part === true ? '' : undefined}
    >
      {words === undefined ? text : null}
    </span>
  ) as HTMLElement;
  if (words === undefined) return el;
  if (cut !== 'middle') {
    // plain words, as most rows': written once, nothing kept
    if (typeof words !== 'object' && typeof trails !== 'object') writeCutText(el, written(words), !!trails);
    else {
      const now = held<string | number | undefined>(words, '');
      const after = held<boolean>(trails, false);
      watch([now, after], () => writeCutText(el, written(now.value), after.value));
    }
    return el;
  }
  const now = held<string | number | undefined>(words, '');
  const whole = document.createTextNode('');
  el.append(<span class={classes.whole}>{whole}</span>);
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
    const t = written(now.value);
    setText(whole, t);
    const drawn = room.value > 0 ? cutMiddle(t, room.value, size, keep.value, el) : t;
    setAttr(el, 'data-cut', drawn === t ? false : drawn);
  });
  return el;
}

/**
 * A name and what trails it on one line (styles §10): all of it where it fits; else what trails goes first, whole (a
 * `CutText` that `trails` while a word of it fits; anything else, a count or a kind, all of it), and the name (a
 * `CutText`, first) is cut only once it is alone. Its tip says its parts (`data-tip-part`) whole while one is cut or
 * gone; `tip: false`: its host's does (a row's `data-tip-row`).
 */
export function CutLine(
  props: { children: Child; class?: string; tip?: boolean } & Omit<ElementProps<HTMLSpanElement>, 'class' | 'children'>,
) {
  const { children, class: cls, tip = true, ...rest } = props;
  return (
    <span
      {...rest}
      class={cls ? `${classes.line} ${cls}` : classes.line}
      data-cut-line=""
      data-tip-overflow={tip ? '' : undefined}
    >
      {children}
    </span>
  );
}
