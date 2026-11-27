/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History (viewer › History and Log): `@molstar/ui`'s `HistoryView` over `plugin.models.history`, its every control a
// command (`history.undo`, `history.redo`, `history.go { step }`, Start `step: 0`), so a key, the command menu, an
// agent and the panel do the same and the status line says each result.

import type { IconName } from '@molstar/ui/components/icon/icon';
import { domView } from '@molstar/ui/dom';
import { DefaultHistoryOriginIcons, DefaultHistoryViewLabels, HistoryView } from '@molstar/ui/history/history-view';
import type { StructViewContext } from '../../spec.js';
import type { StructViewer } from '../../viewer.js';

/** Who ran a step, by the plugin's origins (plugin › Commands › Origin): the icon and the name. */
export const HistoryOriginIcons: Readonly<Record<string, IconName>> = {
  ...DefaultHistoryOriginIcons,
  host: 'app-window',
  file: 'file',
};

const OriginNames: Readonly<Record<string, string>> = {
  host: 'The page',
  file: 'A file',
};

/** The panel's commands: what History's controls run. */
export function historyActions(viewer: StructViewer) {
  return {
    undo: () => viewer.run('history.undo'),
    redo: () => viewer.run('history.redo'),
    moveTo: (step: number | undefined) => viewer.run('history.go', { step: step ?? 0 }),
  };
}

/** History's panel: the steps, Start at the top, the list opened at the position. */
export const HistoryPanel = domView<StructViewContext>(({ ctx: { viewer, plugin } }) => (
  <div data-history-panel="" style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}>
    <HistoryView
      history={plugin.models.history}
      actions={historyActions(viewer)}
      originIcons={HistoryOriginIcons}
      labels={{
        empty: 'Nothing has happened yet.',
        origin: (kind) => OriginNames[kind] ?? DefaultHistoryViewLabels.origin(kind),
      }}
    />
  </div>
));
