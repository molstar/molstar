/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History's and the Log's part views (viewer › History and Log): one chunk loaded at the first open of either, mounted
// into the part's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';

/** Loads the panels' chunk (once; a test or a host may load it ahead). */
export const loadHistoryPanels = () => import('./history-view.js');

function lazy(pick: (m: Awaited<ReturnType<typeof loadHistoryPanels>>) => ViewRenderer<StructViewContext>) {
  return {
    mount(host, ctx, scope) {
      let gone = false;
      let unmount: (() => void) | undefined;
      void loadHistoryPanels().then((m) => {
        if (!gone) unmount = pick(m).mount(host, ctx, scope);
      });
      return () => {
        gone = true;
        unmount?.();
      };
    },
  } satisfies ViewRenderer<StructViewContext>;
}

/** History: the running tasks, then the steps (`core.tab.history`). */
export const HistoryTabView: ViewRenderer<StructViewContext> = lazy((m) => m.HistoryPanel);

/** The Log: a card of its own, opened from History's header and from the status line (`core.card.log`). */
export const LogCardView: ViewRenderer<StructViewContext> = lazy((m) => m.LogPanel);
