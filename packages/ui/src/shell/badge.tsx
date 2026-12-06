/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Show } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import type { ViewRef } from './layout.js';
import type { ShellLabels } from './shell-labels.js';
import type { ShellModel } from './shell-model.js';

/** A view's badge (`ShellViewDef.badge`, shell §2): a count or a short mark. */
export type BadgeValue = number | string | undefined;

/** What a badge shows: none for undefined, an empty mark or 0. */
export function badgeText(v: BadgeValue): string | undefined {
  return v === undefined || v === '' || v === 0 ? undefined : String(v);
}

/** What a badge counts in a sum (the folded bottom group's button, shell §3.3): a number its value, a mark 1. */
export function badgeCount(v: BadgeValue): number {
  return typeof v === 'number' ? v : v ? 1 : 0;
}

/** A view's name with its badge's number read with it (shell §2, badges: "Issues, 3"); a mark is not read. */
export function badgedName(labels: ShellLabels, title: string, v: BadgeValue): string {
  return typeof v === 'number' && v !== 0 ? labels.badged(title, v) : title;
}

/** A button's name with its view's badge read with it (`badgedName`), following both; the title alone without a badge. */
export function badgedLabel(
  labels: ShellLabels,
  title: string | ReadonlyState<string>,
  badge: ReadonlyState<BadgeValue> | undefined,
): string | ReadonlyState<string> {
  if (!badge) return title;
  if (typeof title === 'string') return derive(badge, (v) => badgedName(labels, title, v));
  return derive([title, badge], (t, v) => badgedName(labels, t, v));
}

/**
 * The badge on a button (shell §3.2, §3.3; `--msui-shell-badge`): a pill in the accent at its top right, taking no
 * pointer, hidden from assistive tech (the button's name reads it).
 */
export function Badge(props: { value: ReadonlyState<BadgeValue> | undefined }) {
  if (!props.value) return null;
  return (
    <Show when={derive(props.value, badgeText)}>
      {(text) => (
        <span class={classes.badge} data-badge={text} aria-hidden="true">
          {text}
        </span>
      )}
    </Show>
  );
}

/**
 * A button's changed mark (shell §3.2), for `of`, a view's ref or a mark of several views: its name with the mark read
 * ("Notes, changed"; `bare`: none while unmarked, a button whose text is its name) and its `data-changed` (present
 * while marked: a dot drawn by the shell's style, under a badge).
 */
export function changedProps(
  shell: ShellModel,
  of: ViewRef | ReadonlyState<boolean>,
  name: string | ReadonlyState<string>,
  bare?: boolean,
): { 'aria-label': ReadonlyState<string | undefined>; 'data-changed': ReadonlyState<string | undefined> } {
  const marked = typeof of === 'string' ? shell.changedViews.marked(of) : of;
  const named = (m: boolean, n: string) => (m ? shell.labels.changed(n) : bare ? undefined : n);
  return {
    'aria-label': typeof name === 'string' ? derive(marked, (m) => named(m, name)) : derive([marked, name], named),
    // the flag written as a present attribute (`setAttr`: true is ''), its type a data attribute's
    'data-changed': marked as never,
  };
}

/** A view's name in a menu row, its mark read with it (shell §3.2: More's rows). */
export function changedName(shell: ShellModel, ref: ViewRef, name: string): string {
  return shell.changedViews.changed.value.has(ref) ? shell.labels.changed(name) : name;
}
