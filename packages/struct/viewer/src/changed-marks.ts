/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The views changed out of sight (viewer › Layout, Changed marks; ui shell §3.2): the History tab (its Log) when a
// warning or an error is written, Snapshots when a snapshot is added from elsewhere (a command, a load), the State
// tree when a cell fails. The shell marks a view not shown only and clears the mark when it shows, so a change the
// person makes in a view (it is shown) is never marked.

import { listen } from '@molstar/core/reactive';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { StructPlugin } from '@molstar/struct-plugin';

/** The views that are marked, by the change that marks them. */
export const ChangedViewIds = {
  log: 'core.tab.history',
  snapshots: 'core.tab.snapshots',
  state: 'core.tab.state-tree',
};

/**
 * Follows the plugin and marks the registered views (`known`) in `shell` when their content changes: what is there when
 * it starts is not a change. Returns what stops it.
 */
export function followChangedViews(
  plugin: StructPlugin,
  shell: Pick<ShellModel, 'markChanged'>,
  known: (id: string) => boolean,
): () => void {
  const stops: (() => void)[] = [];
  const mark = (id: string) => {
    if (known(id)) shell.markChanged(id);
  };

  // the Log: a warning or an error written, or the same one written again (its count)
  const log = plugin.models.log;
  const problems = () =>
    new Map(
      log.entries.value.filter((e) => e.kind === 'warning' || e.kind === 'error').map((e) => [e.id, e.count ?? 1]),
    );
  let seenProblems = problems();
  stops.push(
    listen(log.entries, () => {
      const now = problems();
      for (const [id, count] of now) {
        if ((seenProblems.get(id) ?? 0) < count) {
          mark(ChangedViewIds.log);
          break;
        }
      }
      seenProblems = now;
    }),
  );

  // Snapshots: a step that was not there (a step's id is its take of the key: a retake is another)
  const snapshots = plugin.models.snapshots;
  if (snapshots) {
    let seen = new Set(snapshots.steps.value.map((s) => s.id));
    stops.push(
      listen(snapshots.steps, () => {
        const now = new Set(snapshots.steps.value.map((s) => s.id));
        for (const id of now) {
          if (!seen.has(id)) {
            mark(ChangedViewIds.snapshots);
            break;
          }
        }
        seen = now;
      }),
    );
  }

  // the State tree: a cell that fails
  const tree = 'stateTree' in plugin.models ? plugin.models.stateTree : undefined;
  if (tree) {
    const failed = () => new Set(tree.nodes.filter((n) => n.failed).map((n) => n.ref));
    let seen = failed();
    stops.push(
      listen(tree.revision, () => {
        const now = failed();
        for (const ref of now) {
          if (!seen.has(ref)) {
            mark(ChangedViewIds.state);
            break;
          }
        }
        seen = now;
      }),
    );
  }
  return () => {
    for (const stop of stops.splice(0)) stop();
  };
}
