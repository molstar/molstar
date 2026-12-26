/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a view is composed of (styles §8), beside its rows: so a view, an extension's too, never sets its own padding,
// gaps or type.

import { type Child, type MaybeReactive, onCleanup } from '../../dom/index.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/blocks.module.css.js';

/** A run of a view's content with the view's rhythm: blocks a step apart (`--msui-space-2`), at the view's inset. */
export function ViewStack(props: { children: Child; gap?: 'sections' | 'blocks'; class?: string }) {
  return (
    <div class={props.class ? `${classes.stack} ${props.class}` : classes.stack} data-gap={props.gap ?? 'blocks'}>
      {props.children}
    </div>
  );
}

/**
 * A small heading inside a view (a group of rows without a fold): xs, muted, on the text column. `level` 2: in a panel
 * that no heading is over (a popover on a page).
 */
export function ViewHeading(props: { children: Child; level?: 2 | 3 }) {
  const H = props.level === 2 ? 'h2' : 'h3';
  return <H class={classes.heading}>{props.children}</H>;
}

/** A row of tools for the whole view (a search, filters, Add), above its content: a row high, at the inset. */
export function ViewToolbar(props: { children: Child; label?: MaybeReactive<string>; class?: string }) {
  return (
    <div
      class={props.class ? `${classes.toolbar} ${props.class}` : classes.toolbar}
      role="toolbar"
      data-view-toolbar=""
      aria-label={props.label}
    >
      {props.children}
    </div>
  );
}

/**
 * What an empty view says (styles §8): what goes here and how to get it, one line, an action under it; at the
 * inset, not centered in a void.
 */
export function ViewEmpty(props: { children: Child; action?: Child }) {
  return (
    <div class={classes.empty}>
      <p class={classes.emptyText}>{props.children}</p>
      {props.action ? <div class={classes.emptyAction}>{props.action}</div> : null}
    </div>
  );
}

/**
 * An error in the content (not a toast): a line at the inset, in the danger color, with what to do. `quiet`: said when
 * the reader is idle (`status`), not at once.
 */
export function ViewError(props: { children: Child; action?: Child; quiet?: boolean }) {
  return (
    <div class={classes.error} role={props.quiet ? 'status' : 'alert'}>
      <Icon name="circle-alert" />
      <span>{props.children}</span>
      {props.action ?? null}
    </div>
  );
}

/**
 * What stands in the way of a control's effect, right under it, with the way out ("A part's color lies over it", Clear):
 * a muted line at the inset, its action after it. Not an error (`ViewError`) nor an empty view (`ViewEmpty`).
 */
export function ViewNote(props: { children: Child; action?: Child }) {
  return (
    <div class={classes.note} role="status">
      <span>{props.children}</span>
      {props.action ?? null}
    </div>
  );
}

/**
 * A part of a view stacked over another (styles §8.4): as tall as its content (a list's rows), at most what the parts
 * under it leave (it scrolls then), the room left over under the last part; `fill` takes all the room instead (a list
 * in a `ViewSplit` part). Marked `data-view-part` (the styles read it).
 */
export function ViewPart(props: { children: Child; fill?: boolean }) {
  return <div {...viewPart(props.fill)}>{props.children}</div>;
}

/** A `ViewPart`'s props, for an element of a view's own that is the part (its handlers, its ref): spread on it. */
export function viewPart(fill?: boolean): { class: string; 'data-view-part': 'fill' | 'fit' } {
  return { class: classes.part, 'data-view-part': fill ? 'fill' : 'fit' };
}

/**
 * A view's footer of actions (an `ActionFooter`, Apply / Cancel): under the body's scroll, at the view's bottom, while
 * the content scrolls (styles §8.4). Written anywhere in the view, it moves itself into its body's footer slot once in
 * place, and goes with the view's scope. Outside a shell view (no slot) it stays where it is written.
 */
export function ViewFooter(props: { children: Child }) {
  const el = (<div class={classes.footer}>{props.children}</div>) as HTMLElement;
  queueMicrotask(() => {
    const slot = el.closest('[data-view-body]')?.querySelector(':scope > [data-view-footer]');
    if (slot && el.parentElement !== slot) slot.append(el);
  });
  onCleanup(() => el.remove());
  return el;
}
