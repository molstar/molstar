/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// History and the Log in one panel (viewer › History and Log): `@molstar/ui`'s `HistoryView` over
// `plugin.models.history`, its every control a command (`history.undo`, `history.redo`, `history.go { step }`, Start
// `step: 0`), so a key, the command menu, an agent and the panel do the same and the status line says each result;
// under it ui's `LogView` over `plugin.models.log` (an entry's action runs its command).

import { derive } from '@molstar/core/reactive';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { domView, focusables, Show } from '@molstar/ui/dom';
import { HistoryView } from '@molstar/ui/history/history-view';
import { LogView } from '@molstar/ui/log/log-view';
import { ViewSplit } from '@molstar/ui/components/view/view-split';
import { TaskList } from '@molstar/ui/status/task-list';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import type { StructViewer } from '../../viewer.js';
import { type KeptHistory, keptHistory } from './history-tab.js';

/** Who ran a step, by the plugin's origins (plugin › Commands › Origin): the icon and the name. */
export const HistoryOriginIcons: Readonly<Record<string, IconName>> = {
  person: 'user',
  agent: 'bot',
  script: 'file-code',
  url: 'download',
  link: 'link',
  host: 'app-window',
  file: 'file',
};

const OriginNames: Readonly<Record<string, string>> = {
  person: 'You',
  agent: 'The assistant',
  script: 'A script',
  url: 'A link',
  link: 'A linked view',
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

/** The Log's kept share of the panel (0–1) in the `layout` store (`history.log`, a person's resize; a px of before: none). */
function keptLogShare(plugin: StructViewContext['plugin']): number | undefined {
  const h = keptHistory(plugin).log;
  return typeof h === 'number' && h > 0 && h <= 1 ? h : undefined;
}

/** Keeps a part of History's (the Log's height, its filter) in the `layout` store, beside the rest. */
const keep = (viewer: StructViewContext['viewer'], plugin: StructViewContext['plugin'], part: KeptHistory) =>
  void viewer.run('settings.set', { area: 'layout', values: { history: { ...keptHistory(plugin), ...part } } });

/**
 * History's panel (viewer › History and Log): the steps above (the running tasks while any, each with its parts and
 * Cancel: the status line's tasks, reporting's one Cancel; then the steps, Start at the top, the list opened at the
 * position), the Log below, a divider the person moves between them (`ViewSplit`), the Log's share kept in the
 * `layout` store (`history.log`).
 */
export const HistoryPanel = domView<StructViewContext>(({ ctx: { viewer, plugin } }) => {
  const layout = plugin.models.settings.group('layout');
  const size = derive(layout, () => keptLogShare(plugin));
  const steps = (
    <div data-history-steps="" style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}>
      <Show when={derive(viewer.status.taskTree, (t) => t.length > 0)}>
        {() => (
          <TaskList
            status={viewer.status}
            returnFocus={() => focusables(steps).find((el) => !el.closest('[data-task-row]'))}
          />
        )}
      </Show>
      <HistoryView
        history={plugin.models.history}
        actions={historyActions(viewer)}
        originIcons={HistoryOriginIcons}
        labels={{
          empty: 'Nothing has happened yet.',
          origin: (kind) => OriginNames[kind] ?? kind,
        }}
      />
    </div>
  ) as HTMLElement;
  return (
    <div data-history-panel="" style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}>
      {ViewSplit({
        top: steps,
        bottom: (<LogPanel viewer={viewer} plugin={plugin} />) as HTMLElement,
        size,
        label: 'Resize the log',
        onResize: (share) => keep(viewer, plugin, { log: share }),
      })}
    </div>
  );
});

/** The Log (History's lower part): every message with its detail and code, the filters, a repeat as one entry with its count. */
function LogPanel(props: Pick<StructViewContext, 'viewer' | 'plugin'>) {
  const { viewer, plugin } = props;
  return (
    <section
      data-log-panel=""
      aria-label="Log"
      style={{ display: 'flex', flexDirection: 'column', flex: '1', minHeight: '0' }}
    >
      <LogView
        log={plugin.models.log}
        onAction={(a) => void viewer.run(a.command, a.params ?? {})}
        // the person's filter kept (`history.filter`), read back when the viewer is made
        onFilter={(filter) => keep(viewer, plugin, { filter })}
      />
    </section>
  );
}
