/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list's smaller parts: a group's head and a fold's chevron and timing (list §1), the hovered row's writer
// (list §3).

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { milliseconds } from '../../styles/transitions.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/grouped-list.module.css.js';

/**
 * A group's head (list §1): a treeitem of level 1, its label, its count after a gap, its fold chevron at the end as
 * `Expandable`'s (the toggle `TreeNavigation` clicks for → and ←); a press anywhere on it, Enter and Space fold it.
 */
export function ListHead(props: {
  label: ReadonlyState<string>;
  count: ReadonlyState<string>;
  open: ReadonlyState<boolean>;
  /** Its place among the drawn groups, from 0, and their number. */
  at: ReadonlyState<number>;
  of: ReadonlyState<number>;
  onToggle(): void;
}) {
  return (
    <div
      role="treeitem"
      class={classes.head}
      aria-level="1"
      aria-expanded={derive(props.open, String)}
      aria-posinset={derive(props.at, (i) => String(i + 1))}
      aria-setsize={derive(props.of, String)}
      onClick={(e: MouseEvent) => {
        (e.currentTarget as HTMLElement).focus({ preventScroll: true });
        props.onToggle();
      }}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.target !== e.currentTarget || (e.key !== 'Enter' && e.key !== ' ')) return;
        e.preventDefault();
        props.onToggle();
      }}
    >
      <span class={classes.headLabel}>{props.label}</span>
      <span class={classes.count}>{props.count}</span>
      <FoldChevron onToggle={props.onToggle} />
    </div>
  );
}

/** A fold's chevron (list §1): one `chevron-down` turned by its row's `aria-expanded`; a press toggles, the row's own
 * press not taken. */
export function FoldChevron(props: { onToggle(): void }) {
  return (
    <span
      class={classes.toggle}
      data-tree-toggle=""
      aria-hidden="true"
      onClick={(e: MouseEvent) => {
        e.stopPropagation();
        props.onToggle();
      }}
    >
      <Icon name="chevron-down" class={classes.chevron} />
    </span>
  );
}

/** A fold's duration and easing. */
export interface FoldTiming {
  readonly duration: number;
  readonly easing: string;
}

/**
 * A fold's timing from the list's tokens (styles §7.1): opening enters (`--msui-motion-base`, `--msui-ease`), closing
 * exits (`--msui-motion-fast`, `--msui-ease-in`); without the tokens (no styles), the defaults.
 */
export function foldTiming(el: Element, open: boolean): FoldTiming {
  const style = typeof getComputedStyle === 'function' ? getComputedStyle(el) : undefined;
  const token = (name: string) => style?.getPropertyValue(name).trim() ?? '';
  const d = token(open ? '--msui-motion-base' : '--msui-motion-fast');
  return {
    duration: d ? milliseconds(d) : open ? 200 : 100,
    easing: token(open ? '--msui-ease' : '--msui-ease-in') || (open ? 'ease-out' : 'ease-in'),
  };
}

/** The last member of a selection (the last added), if any. */
export function lastOf<K>(keys: ReadonlySet<K> | undefined): K | undefined {
  let last: K | undefined;
  if (keys) for (const k of keys) last = k;
  return last;
}

/**
 * Writes the row under the pointer into the app's `hovered` (list §3), only when it changes; clears only what it wrote
 * (a hover another writer set is never its to clear).
 */
export class HoverWriter {
  readonly #hovered: State<string | undefined>;
  #wrote: string | undefined = undefined;

  constructor(hovered: State<string | undefined>) {
    this.#hovered = hovered;
  }

  /** A pointer over `target` (a `pointerover`'s): the row it is in, none elsewhere. */
  over(target: Element | null): void {
    const key = target?.closest<HTMLElement>('[data-row-key]')?.dataset.rowKey;
    this.#wrote = key;
    if (key !== this.#hovered.value) this.#hovered.set(key);
  }

  /** The pointer left the list. */
  leave(): void {
    this.#wrote = undefined;
    if (this.#hovered.value !== undefined) this.#hovered.set(undefined);
  }

  /** The list goes: the hover it wrote, if still current, is cleared. */
  release(): void {
    const key = this.#wrote;
    this.#wrote = undefined;
    if (key !== undefined && this.#hovered.value === key) this.#hovered.set(undefined);
  }

  /** The rows changed (a filter, a fold): the hover it wrote is cleared when its row is no longer shown. */
  keepIf(shown: (key: string) => boolean): void {
    const key = this.#wrote;
    if (key !== undefined && this.#hovered.value === key && !shown(key)) this.release();
  }
}
