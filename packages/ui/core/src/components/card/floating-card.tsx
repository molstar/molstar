/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import {
  bind,
  type Child,
  deepActiveElement,
  FocusableAncestor,
  type MaybeReactive,
  observeResize,
  setAttr,
  uniqueId,
} from '../../dom/index.js';
import { Button } from '../button/button.js';
import { CutText } from '../cut-text/cut-text.js';
import { Glyph } from '../icon/glyph.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { lucideChevronRight } from '../icon/_generated/lucide/chevron-right.js';
import { lucideX } from '../icon/_generated/lucide/x.js';
import { dismissable } from '../popover/dismiss.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/card.module.css.js';

/** Where a card lies over what it is in (card §2): its middle, dimmed under it, or a corner, the rest left live. */
export type CardAt = 'center' | 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

/** A card's own text (English by default). */
export interface CardLabels {
  fold: string;
  unfold: string;
  close: string;
}

export const DefaultCardLabels: CardLabels = { fold: 'Fold', unfold: 'Unfold', close: 'Close' };

/** A card's surface, a window's too (card §1): its edge, shadow, corners and ground. */
export const cardSurface: string = classes.surface;
/** A card's header and title, a view's too (card §1). */
export const cardHeader: string = classes.header;
export const cardTitle: string = classes.title;
/** The room a card lies in, over what it is in (card §2): with `data-at`. */
export const cardRoom: string = classes.room;

export interface FloatingCardProps {
  /** Its title, and its accessible name. */
  title: MaybeReactive<string>;
  /** Its body: it wraps, and scrolls where the room is short. */
  children: Child;
  /** Under the body (a step's arrows): one line. */
  footer?: Child;
  /** Close pressed, or Escape with the focus in it: the app takes it away. None: neither. */
  onClose?(): void;
  /** Over what it is in (its nearest positioned ancestor), at a corner or the middle. None: where it is laid out. */
  at?: CardAt;
  /** Its size: px or CSS. Default: a share of its room wide (220 to 320 px), as high as its content; never past its room. */
  width?: number | string;
  height?: number | string;
  /** Whether it has a Fold; without one it stays open. Default true. */
  folds?: boolean;
  /**
   * What the person chose, folded or open; undefined before they did: `startsFolded` then. Given, the app keeps it (a
   * card made anew for each step stays as it was left).
   */
  folded?: State<boolean | undefined>;
  startsFolded?: MaybeReactive<boolean>;
  /**
   * Where the focus goes when it closed with the focus in it, by what it was in (over a stage, `stageCanvas`). Default:
   * the nearest around it that takes the focus.
   */
  refocus?(around: Element): HTMLElement | undefined;
  /** Its element. */
  ref?(el: HTMLElement): void;
  labels?: Partial<CardLabels>;
}

const size = (v: number | string | undefined) => (typeof v === 'number' ? `${v}px` : v);

/**
 * A card over an app's content (card §1): a title, Fold and Close, a body that wraps and scrolls, an optional footer. It
 * needs no shell: it lies where it is laid out (a stage's lead), or with `at` over the box it is in. It follows nothing: a
 * card beside a row or a button is one in a `Floating` (popover §1), which places it and keeps it there.
 */
export function FloatingCard(props: FloatingCardProps): HTMLElement {
  const labels = { ...DefaultCardLabels, ...props.labels };
  const choice = props.folded ?? new State<boolean | undefined>(undefined);
  const starts = new State(false);
  bind(props.startsFolded ?? false, (s) => starts.set(s));
  const folds = props.folds ?? true;
  const folded = derive([choice, starts], (c, s) => folds && (c ?? s));
  const body = uniqueId('msui-card');
  const named = uniqueId('msui-card-title');
  let viewport: HTMLElement | undefined;
  let around: Element | null | undefined;
  const refocus = () =>
    (around && props.refocus?.(around)) ?? around?.closest<HTMLElement>(FocusableAncestor) ?? undefined;
  // read before it goes: it is in no document after
  const closing = () => {
    around = card.closest('[data-at]')?.parentElement ?? card.parentElement;
    props.onClose?.();
  };
  const card = (
    <section
      class={`${classes.surface} ${classes.card}`}
      data-msui-card=""
      aria-labelledby={named}
      style={{ '--msui-card-w': size(props.width), '--msui-card-h': size(props.height) } as never}
    >
      <header class={classes.header}>
        <div id={named} class={classes.title}>
          <CutText text={props.title} />
        </div>
        {folds ? (
          <Button
            variant="ghost"
            size="sm"
            icon={derive(folded, (f) => <Glyph glyph={f ? lucideChevronRight : lucideChevronDown} />)}
            title={derive(folded, (f) => (f ? labels.unfold : labels.fold))}
            aria-expanded={derive(folded, (f) => !f)}
            aria-controls={body}
            onClick={() => choice.set(!folded.value)}
          />
        ) : null}
        {props.onClose ? (
          <Button
            variant="ghost"
            size="sm"
            icon={lucideX}
            title={labels.close}
            onClick={() => {
              closing();
              // gone with the focus on its Close: never dropped to the page
              queueMicrotask(() => {
                const now = deepActiveElement();
                if (!card.isConnected && (!now || now === document.body)) refocus()?.focus({ preventScroll: true });
              });
            }}
          />
        ) : null}
      </header>
      <ScrollArea
        id={body}
        class={classes.body}
        contentClass={classes.content}
        viewportRef={(el) => {
          viewport = el;
        }}
      >
        {props.children}
      </ScrollArea>
      {props.footer === undefined ? null : <footer class={classes.footer}>{props.footer}</footer>}
    </section>
  ) as HTMLElement;
  const area = viewport?.closest<HTMLElement>(`.${classes.body}`);
  const footer = card.querySelector<HTMLElement>(`.${classes.footer}`);
  // what scrolls is reached by the keyboard; what does not is no stop
  if (viewport) {
    const el = viewport;
    const reach = () => setAttr(el, 'tabindex', el.scrollHeight > el.clientHeight + 1 ? '0' : undefined);
    const observer = observeResize(el, reach);
    if (el.firstElementChild) observer?.observe(el.firstElementChild);
  }
  bind(folded, (f) => {
    setAttr(card, 'data-folded', f);
    if (area) area.hidden = f;
    if (footer) footer.hidden = f;
  });
  // another title is another text: read from its start
  bind(props.title, () => {
    if (viewport?.scrollTop) viewport.scrollTop = 0;
  });
  // Escape closes it as it does a window: with the focus in it (card §3)
  if (props.onClose) dismissable({ layer: () => card, close: closing, outside: false, ownsKey: () => false, refocus });
  props.ref?.(card);
  if (!props.at) return card;
  return (
    <div class={classes.room} data-at={props.at}>
      {card}
    </div>
  ) as HTMLElement;
}
