/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History and the Log (viewer › History and Log): `@molstar/ui`'s `HistoryView` over `plugin.models.history`, its every
// control a command (`history.undo`, `history.redo`, `history.go { step }`, Start `step: 0`), so a key, the command
// menu, an agent and the panel do the same and the status line says each result; its header opens the Log, ui's
// `LogView` over `plugin.models.log` (an entry's action runs its command).

import { derive } from '@molstar/core/reactive';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { domView, Show } from '@molstar/ui/dom';
import { DefaultHistoryOriginIcons, DefaultHistoryViewLabels, HistoryView } from '@molstar/ui/history/history-view';
import { LogAll } from '@molstar/ui/log/log-model';
import { LogView } from '@molstar/ui/log/log-view';
import { TaskList } from '@molstar/ui/status/task-list';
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

/**
 * History's panel: the running tasks while any (each with its parts and Cancel: the status line's tasks, reporting's
 * one Cancel), then the steps, Start at the top, the list opened at the position.
 */
export const HistoryPanel = domView<StructViewContext>(({ ctx: { viewer, plugin } }) => (
  <div data-history-panel="" style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}>
    <Show when={derive(viewer.status.taskTree, (t) => t.length > 0)}>{() => <TaskList status={viewer.status} />}</Show>
    <HistoryView
      history={plugin.models.history}
      actions={historyActions(viewer)}
      originIcons={HistoryOriginIcons}
      labels={{
        empty: 'Nothing has happened yet.',
        origin: (kind) => OriginNames[kind] ?? DefaultHistoryViewLabels.origin(kind),
      }}
      // the whole log from here: a failure's Show may have left it at the problems
      onOpenLog={() => {
        plugin.models.log.setFilter(LogAll);
        void viewer.run('view.open', { view: LogCard });
      }}
    />
  </div>
));

/** The Log card's id. */
export const LogCard = 'core.card.log';

/** The Log: every message with its detail and code, the filters, a repeat as one entry with its count. */
export const LogPanel = domView<StructViewContext>(({ ctx: { viewer, plugin } }) => (
  <div data-log-panel="" style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}>
    <LogView log={plugin.models.log} onAction={(a) => void viewer.run(a.command, a.params ?? {})} />
  </div>
));
