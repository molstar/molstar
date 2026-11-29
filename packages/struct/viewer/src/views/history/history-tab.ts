/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History's part view (viewer › History and Log: the steps, the Log under them): its chunk loaded at the first open,
// mounted into the part's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import type { LogFilter, LogKind } from '@molstar/ui/log/log-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';

const Kinds: readonly string[] = ['info', 'success', 'warning', 'error', 'debug'];

/** What History keeps in the `layout` store (`history`): the Log's height (px) and the person's filter. */
export interface KeptHistory {
  readonly log?: number;
  readonly filter?: LogFilter;
}

export function keptHistory(plugin: StructPlugin): KeptHistory {
  return (plugin.models.settings.group('layout').value.history ?? {}) as KeptHistory;
}

/** The Log's kept filter, checked (a kept value from another version is dropped): the kinds known, the source a name. */
export function keptLogFilter(plugin: StructPlugin): LogFilter | undefined {
  const f = keptHistory(plugin).filter as { kinds?: unknown; source?: unknown } | undefined;
  if (!f || typeof f !== 'object') return undefined;
  const kinds = Array.isArray(f.kinds) ? (f.kinds.filter((k) => Kinds.includes(k)) as LogKind[]) : [];
  const source = typeof f.source === 'string' || f.source === null ? f.source : undefined;
  return { ...(kinds.length ? { kinds } : {}), ...(source !== undefined ? { source } : {}) };
}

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

/** History: the running tasks, the steps, the Log under them (`core.tab.history`). */
export const HistoryTabView: ViewRenderer<StructViewContext> = lazy((m) => m.HistoryPanel);
