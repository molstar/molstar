/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History's part view (viewer › History and Log: the steps, the Log under them): its chunk loaded at the first open,
// mounted into the part's host once loaded; closed before then, nothing is mounted.

import type { ViewRenderer } from '@molstar/ui/dom';
import { type LogFilter, LogKinds } from '@molstar/ui/log/log-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { lazyView } from '@molstar/ui/shell/view-frame';

/** What History keeps in the `layout` store (`history`): the Log's share of the panel (0–1) and the person's filter. */
export interface KeptHistory {
  readonly log?: number;
  readonly filter?: LogFilter;
}

export function keptHistory(plugin: StructPlugin): KeptHistory {
  return (plugin.models.settings.group('layout').value.history ?? {}) as KeptHistory;
}

/**
 * Follows the Log's kept filter (viewer › History and Log): applied when it changes (the store may load after the
 * viewer is made), never on another layout write (a Show's problems stay); checked: kinds the log knows, a source a
 * name or `null`. Returns its stop.
 */
export function followLogFilter(plugin: StructPlugin): () => void {
  let last = '';
  const apply = () => {
    const f = keptHistory(plugin).filter;
    const key = JSON.stringify(f ?? 0);
    if (key === last) return;
    last = key;
    if (!f) return;
    const kinds = Array.isArray(f.kinds) ? f.kinds.filter((k) => LogKinds.includes(k)) : [];
    const source = typeof f.source === 'string' || f.source === null ? f.source : undefined;
    plugin.models.log.setFilter(kinds.length ? { kinds, source } : { source });
  };
  apply();
  const sub = plugin.models.settings.group('layout').subscribe(apply);
  return () => sub.unsubscribe();
}

/** Loads the panels' chunk (once; a test or a host may load it ahead). */
export const loadHistoryPanels = () => import('./history-view.js');

function lazy(pick: (m: Awaited<ReturnType<typeof loadHistoryPanels>>) => ViewRenderer<StructViewContext>) {
  // a chunk that fails to load says so: never an empty panel
  return lazyView(() => loadHistoryPanels().then(pick), { what: 'The History panel' });
}

/** History: the running tasks, the steps, the Log under them (`core.tab.history`). */
export const HistoryTabView: ViewRenderer<StructViewContext> = lazy((m) => m.HistoryPanel);
