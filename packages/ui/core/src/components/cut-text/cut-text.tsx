/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, type ElementProps, type MaybeReactive, toStream, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/cut-text.module.css.js';
import { writeCutText } from './cut.js';

/** A text that is given as words: a string or a number, or a state or stream of them. */
type Words = MaybeReactive<string | number | undefined>;

export interface CutTextProps extends Omit<ElementProps<HTMLSpanElement>, 'class' | 'children' | 'part'> {
  /**
   * The text. A host's own content (elements, an icon among words) is taken as it is and cut by the browser, inside a
   * word: text it wants cut as the rest is a `CutText` of its own in it.
   */
  text: Child;
  /** It trails a name in a `CutLine`: dropped whole before the name is cut, and never cut inside its first word. */
  trails?: MaybeReactive<boolean>;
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
 * One whose both ends matter is a `CutMiddle`.
 */
export function CutText(props: CutTextProps) {
  const { text, trails, part, class: cls, ...rest } = props;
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
  // plain words, as most rows': written once, nothing kept
  if (typeof words !== 'object' && typeof trails !== 'object') writeCutText(el, written(words), !!trails);
  else {
    const now = held<string | number | undefined>(words, '');
    const after = held<boolean>(trails, false);
    watch([now, after], () => writeCutText(el, written(now.value), after.value));
  }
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
