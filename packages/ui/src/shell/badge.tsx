/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Show } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import type { ShellLabels } from './shell-labels.js';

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

/** A name with its view's changed mark read with it (shell §3.2, `markChanged`: "Notes, changed"), following both. */
export function markedLabel(
  labels: ShellLabels,
  name: string | ReadonlyState<string>,
  marked: ReadonlyState<boolean>,
): ReadonlyState<string> {
  if (typeof name === 'string') return derive(marked, (m) => (m ? labels.changed(name) : name));
  return derive([name, marked], (n, m) => (m ? labels.changed(n) : n));
}

/**
 * A view's changed mark on its button or tab (shell §3.2, `--msui-shell-mark`): a dot in the accent at its top right
 * while the view changed out of sight, taking no pointer, hidden from assistive tech (the button's name reads it).
 */
export function ChangedMark(props: { marked: ReadonlyState<boolean> }) {
  return (
    <Show when={props.marked}>{() => <span class={classes.changedMark} data-changed="" aria-hidden="true" />}</Show>
  );
}
