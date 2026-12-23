/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  activity,
  effect,
  type Child,
  type MaybeReactive,
  Motion,
  onCleanup,
  markReveal,
  Show,
  setAttr,
  toStream,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { held } from '../../state.js';
import { Glyph } from '../icon/glyph.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { classes } from './_generated/expandable.module.css.js';
import { CutLine, CutText } from '../cut-text/cut-text.js';

export interface ExpandableProps {
  /** The header's text (one line, cut where it is longer: styles §10). */
  title: Child;
  /**
   * Whether it is open. A `State` is set when the header is pressed (the host keeps it, e.g. to remember it); a plain
   * value is how it starts (it keeps its own); a read-only state or a stream is followed (`onToggle` updates its source).
   * Default: closed.
   */
  open?: State<boolean> | MaybeReactive<boolean>;
  /** Told the new state when the header is pressed (after a `State` or a plain value took it). */
  onToggle?(open: boolean): void;
  /** What trails the title in the header, before the chevron (a count, a status): not part of the button. */
  trailing?: Child;
  /**
   * `well` (default): an open panel is a well (`--msui-surface-sunken`) holding its header and body, the header hovers
   * as a row; `flat`: no backgrounds, a header a row high (inside a surface that already is one: an inspector);
   * `concise`: a sub-panel's fold (styles §8.5): its label muted, the chevron right after it, its `trailing` (what
   * differs: "2 changed") muted after that, its body inset a form level (a form in it keeps its section's value
   * column, its labels indented).
   */
  variant?: 'well' | 'flat' | 'concise';
  /** The heading level of the header (an ARIA heading around its button, WAI-ARIA accordion). Default 3. */
  level?: number;
  /**
   * The body's content. Rendered the first time it opens (`lazy`, the default) or at once; then kept while it closes,
   * inert and paused (`activity`: its bindings hold no subscriptions), so what lives in it (a scroll, a draft) stays.
   */
  children: () => Child;
  /**
   * The well's last row, inside it under the body while open (an `ActionFooter`: set defaults at the start, an info
   * line, the section's one action at the end). Placed in the body, so Enter in a field of the body applies it.
   */
  footer?: () => Child;
  /** Render the body at once, not on first open. */
  eager?: boolean;
  class?: string;
  /**
   * A title that names the panel, a description after it (`trailing`): a unit further apart than a title and its count
   * (styles §5, a header's description).
   */
  fixedTitle?: boolean;
}

/**
 * An expandable panel: a header (its title, what trails it, a chevron that turns) that opens and closes a body under it.
 * Opened, it is a quiet well (`variant="well"`) holding both, the header its top and an optional `footer` its bottom;
 * closed, only the header shows, a row that hovers. A person's opening grows the body in, once (never a mount open or a
 * restored one, nor again when the view is shown again), closing plays it back (styles §7.1, `Motion.close`) before it
 * hides. The body
 * stays mounted once rendered, inert and paused while closed (dom §6). Stack several in a grid (`ExpandableList`): each
 * keeps its own state. WAI-ARIA disclosure in an accordion's markup: a button in a heading, `aria-expanded`,
 * `aria-controls` the body, a region named by the header.
 */
export function Expandable(props: ExpandableProps) {
  // A writable state or a plain value takes the toggle here; a read-only source is the caller's to update.
  const own =
    props.open instanceof State
      ? (props.open as State<boolean>)
      : !isState(props.open) && !toStream(props.open)
        ? new State(!!props.open)
        : undefined;
  const source: ReadonlyState<boolean> = own ?? held<boolean>(props.open as MaybeReactive<boolean>, false);
  // What the header says (its chevron turns at once), ahead of the body while it closes.
  const expanded = new State(source.value);
  // Whether the body shows: off only once a closing played.
  const shown = new State(source.value);
  // Rendered once it first opened (or at once, `eager`).
  const rendered = new State(!!props.eager || source.value);
  // A person's press on the header is under way: only that opening is revealed (styles §7.1), never a mount open or a
  // kept open state the host restores.
  let pressed = false;
  const id = uniqueId('msui-expandable');
  let body!: HTMLElement;
  let header!: HTMLElement;
  let closing: Animation | undefined;

  const stopClosing = () => {
    closing?.cancel();
    closing = undefined;
  };
  onCleanup(stopClosing);

  // The panel as a function of its source: open at once, close after the closing played (where it plays).
  const apply = (open: boolean) => {
    const byPerson = pressed;
    pressed = false;
    if (open === expanded.value) return;
    stopClosing();
    expanded.set(open);
    if (open) {
      rendered.set(true);
      shown.set(true);
      // revealed once (`markReveal`): put back or shown again later (a kept view, a tab), it does not replay
      if (byPerson) markReveal(body, 'grow');
      return;
    }
    const anim = shown.value ? Motion.close?.(body, 'grow') : undefined;
    if (!anim) {
      shown.set(false);
      return;
    }
    closing = anim;
    anim.finished.then(
      () => {
        if (closing !== anim) return;
        closing = undefined;
        shown.set(false);
        anim.cancel();
      },
      () => {},
    );
  };
  // Paused with its scope (dom §6): resumed, it follows the value it missed.
  effect(source, apply);

  const toggle = () => {
    const next = !expanded.value;
    // consumed here: the press is applied now (or its scope is paused and it is not), never kept for a later change
    pressed = true;
    if (own) own.set(next);
    else apply(next);
    pressed = false;
    props.onToggle?.(next);
  };

  // concise: the chevron right after the title, what trails after both, a line of its own
  const concise = props.variant === 'concise';
  const chevron = <Glyph glyph={lucideChevronDown} class={classes.chevron} />;
  const trailing =
    props.trailing != null ? <CutText text={props.trailing} part trails class={classes.trailing} /> : null;
  const root = (
    <section
      class={props.class ? `${classes.expandable} ${props.class}` : classes.expandable}
      data-variant={props.variant ?? 'well'}
      data-title-fixed={props.fixedTitle ? '' : undefined}
    >
      <div class={classes.head} role="heading" aria-level={String(props.level ?? 3)}>
        <button
          type="button"
          id={`${id}-header`}
          class={classes.header}
          aria-controls={`${id}-body`}
          ref={(el: HTMLElement) => (header = el)}
          onClick={toggle}
        >
          {concise ? <CutText text={props.title} /> : null}
          {concise ? chevron : null}
          {concise && !trailing ? null : (
            <CutLine class={concise ? classes.after : classes.words}>
              {concise ? null : <CutText text={props.title} part />}
              {trailing}
            </CutLine>
          )}
          {concise ? null : chevron}
        </button>
      </div>
      <div
        class={classes.body}
        id={`${id}-body`}
        role="region"
        aria-labelledby={`${id}-header`}
        data-footer={props.footer ? '' : undefined}
        ref={(el: HTMLElement) => (body = el)}
      >
        {/* Kept once rendered; closed, inert and paused (`activity`). Its `hidden` is written outside it (below), or it
            would pause with it. */}
        <Show when={rendered}>
          {() =>
            activity(shown.asReadonly, () =>
              props.footer ? (
                <>
                  {props.children()}
                  {props.footer()}
                </>
              ) : (
                props.children()
              ),
            )
          }
        </Show>
      </div>
    </section>
  ) as HTMLElement;

  watch([expanded, shown], () => {
    setAttr(header, 'aria-expanded', String(expanded.value));
    setAttr(root, 'data-open', shown.value);
    setAttr(body, 'hidden', !shown.value);
  });
  return root;
}

/** Expandable panels stacked: a unit apart, each its own. */
export function ExpandableList(props: { children: Child; class?: string }) {
  return <div class={props.class ? `${classes.list} ${props.class}` : classes.list}>{props.children}</div>;
}
