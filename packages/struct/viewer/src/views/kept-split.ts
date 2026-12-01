/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A panel split as Scene is (viewer › Visual language › Layout: a list above, the picked one's editor below, ui's
// `ViewSplit`): the lower part's height the person set, kept in the `layout` store under `splits.<panel>` (a preference
// of the page, never in a session), read back when the panel is made.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StructViewContext } from '../spec.js';

type Splits = Readonly<Record<string, number>>;

const splitsOf = (layout: Readonly<Record<string, unknown>>): Splits =>
  (layout.splits && typeof layout.splits === 'object' ? layout.splits : {}) as Splits;

/** The lower part's kept height (px; undefined: half the panel) and how a move of the divider is kept. */
export function keptSplit(
  ctx: Pick<StructViewContext, 'plugin' | 'viewer'>,
  panel: string,
): { readonly size: ReadonlyState<number | undefined>; onResize(px: number): void } {
  const layout = ctx.plugin.models.settings.group('layout');
  return {
    size: derive(layout, (l) => {
      const h = splitsOf(l)[panel];
      return typeof h === 'number' && h > 0 ? h : undefined;
    }),
    onResize: (px) =>
      void ctx.viewer.run('settings.set', {
        area: 'layout',
        values: { splits: { ...splitsOf(layout.value), [panel]: px } },
      }),
  };
}
