/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list's smaller parts: a group's head and a fold's chevron and timing (list §1).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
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
