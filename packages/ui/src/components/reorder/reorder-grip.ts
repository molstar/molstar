/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createElement, type MaybeReactive } from '../../dom/index.js';
import { Icon } from '../icon/icon.js';
import { classes } from './_generated/reorder.module.css.js';

export interface ReorderGripProps {
  /** Its accessible name: what it moves ("Move 1CBS A:7"). */
  label: MaybeReactive<string>;
  /**
   * The arrows on it: a step up (-1) or down (+1). Returns the `data-id` the row has after the move (the focus goes back
   * to that row's grip), or false when it did not move (an end of the list).
   */
  onStep(delta: -1 | 1): string | false;
}

/**
 * A reorderable list's grip (styles §5, reordering: a list that can be reordered is dragged): the handle of
 * `reorderRows` (the list passes `'[data-grip]'`: a press and drag moves its row, the marks are `reorder/`'s), and its
 * ArrowUp and ArrowDown move the row one place, the focus kept on the moved row's grip. The arrows are the keyboard's
 * path, never the only control. It shows on its row's hover or focus (`.msui-reorder`, styles §8.5). Made without JSX
 * so that the package's `./*` export reaches it.
 */
export function ReorderGrip(props: ReorderGripProps): Node {
  const onKeyDown = (e: KeyboardEvent) => {
    if (e.key !== 'ArrowUp' && e.key !== 'ArrowDown') return;
    e.preventDefault();
    const list = (e.currentTarget as HTMLElement).closest('[data-id]')?.parentElement;
    const id = props.onStep(e.key === 'ArrowUp' ? -1 : 1);
    if (id === false) return;
    // the row is moved in the list (or its content is): the focus goes back to its grip
    queueMicrotask(() =>
      list?.querySelector<HTMLElement>(`:scope > [data-id="${CSS.escape(id)}"] [data-grip]`)?.focus(),
    );
  };
  return createElement('button', {
    type: 'button',
    class: classes.grip,
    'data-grip': '',
    'data-tip': 'Drag to reorder, or press the up and down arrows',
    'aria-label': props.label,
    onKeyDown,
    children: createElement(Icon, { name: 'grip-vertical' }),
  });
}
