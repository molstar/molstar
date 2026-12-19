/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { Show } from '../dom/index.js';
import { classes } from './_generated/selection-bar.module.css.js';
import { SelectionSummary, type SelectionSummaryProps } from './selection-summary.js';

export type { SelectionKindCount, SelectionMoreOptions } from './selection-summary.js';

/** The selection bar's props: its summary's (`SelectionSummaryProps`), its words cut at their end. */
export type SelectionBarProps = Omit<SelectionSummaryProps, 'cut' | 'stop'>;

/**
 * The selection bar (status §2), for a stage's `row` slot: the selection's summary (`SelectionSummary`) in a raised
 * surface a header high: the selection's words with its count (a press: `focus`), its ✕, Narrow to per kind for a mixed
 * set, the app's first actions, ⋯ for the selection's menu. One line: its actions drop their words first (icon only),
 * then its words cut, then a Narrow to. A toolbar: one Tab stop, ← → (Home, End) between its buttons. Nothing is drawn
 * while nothing is selected (the stage's row then holds no bar).
 */
export function SelectionBar(props: SelectionBarProps) {
  // the Tab stop's place, kept while the bar is hidden: it comes back where the person left it
  const stop = { at: 0 };
  return (
    <Show when={derive(props.count, (n) => n > 0)}>
      {() => (
        <SelectionSummary {...props} stop={stop} class={props.class ? `${classes.bar} ${props.class}` : classes.bar} />
      )}
    </Show>
  );
}
