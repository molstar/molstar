/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A panel split as Scene is (viewer › Visual language › Layout: a list above, the picked one's editor below, ui's
// `ViewSplit`): the lower part's share of the panel the person set (0–1: one ratio, styles §8.4), kept in the `layout`
// store under `splits.<panel>` (a preference of the page, never in a session), read back when the panel is made.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StructPanelContext } from '../spec.js';

type Splits = Readonly<Record<string, number>>;

const splitsOf = (layout: Readonly<Record<string, unknown>>): Splits =>
  (layout.splits && typeof layout.splits === 'object' ? layout.splits : {}) as Splits;

/**
 * The lower part's kept share (0–1; undefined: the split's own, half the panel) and how a move of the divider is kept.
 * A kept height of before (px, past 1) is read as none.
 */
export function keptSplit(
  ctx: Pick<StructPanelContext, 'plugin' | 'viewer'>,
  panel: string,
): { readonly size: ReadonlyState<number | undefined>; onResize(share: number): void } {
  const layout = ctx.plugin.models.settings.group('layout');
  return {
    size: derive(layout, (l) => {
      const h = splitsOf(l)[panel];
      return typeof h === 'number' && h > 0 && h <= 1 ? h : undefined;
    }),
    onResize: (share) =>
      void ctx.viewer.run('settings.set', {
        area: 'layout',
        values: { splits: { ...splitsOf(layout.value), [panel]: share } },
      }),
  };
}
