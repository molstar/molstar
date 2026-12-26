/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The views changed out of sight (viewer › Layout, Changed marks; ui shell §3.2): the History tab (its Log) when a
// warning or an error is written, Snapshots when a snapshot is added from elsewhere (a command, a load), Scene
// when a cell fails and the state tree is there, and the state tree's button in it until that shows or
// the cell is mended. The shell marks a view not shown only and clears the mark when it shows, so a change the
// person makes in a view (it is shown) is never marked.

import { listen } from '@molstar/core/reactive';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { SceneStateTree } from './views/scene/scene-state-tree.js';
import type { StructPlugin } from '@molstar/struct-plugin';

/** The views that are marked, by the change that marks them. */
export const ChangedViewIds = {
  log: 'core.tab.history',
  snapshots: 'core.tab.snapshots',
  state: 'core.tab.scene',
};

/**
 * Follows the plugin and marks the registered views (`known`) in `shell` when their content changes: what is there when
 * it starts is not a change. Returns what stops it.
 */
export function followChangedViews(
  plugin: StructPlugin,
  shell: Pick<ShellModel, 'markChanged'>,
  known: (id: string) => boolean,
  stateTree?: Pick<SceneStateTree, 'there' | 'failing'>,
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
    // a step an undo, a redo or a rolled-back run restores is the person's own, not from elsewhere: nothing is marked
    // while the history restores (the engine's list follows the restore at once)
    let seen = new Set(snapshots.steps.value.map((s) => s.id));
    stops.push(
      listen(snapshots.steps, () => {
        const now = new Set(snapshots.steps.value.map((s) => s.id));
        for (const id of now) {
          if (!seen.has(id) && !plugin.models.history.restoring) {
            mark(ChangedViewIds.snapshots);
            break;
          }
        }
        seen = now;
      }),
    );
  }

  // the State tree: a cell that fails
  if (stateTree) stops.push(followFailing(plugin, stateTree, () => mark(ChangedViewIds.state)));
  return () => {
    for (const stop of stops.splice(0)) stop();
  };
}

/**
 * Tells the state tree's button which cells fail, and `more` as others do; returns what stops it. Read off the cells'
 * status (`failedAmong`: a pass over the engine's cells, no node list), the whole set each write: two writes in one batch
 * tell only the last, and a list of the cells it changed would miss the first's.
 */
export function followFailing(
  plugin: StructPlugin,
  stateTree: Pick<SceneStateTree, 'there' | 'failing'>,
  more?: () => void,
): () => void {
  const tree = 'stateTree' in plugin.models ? plugin.models.stateTree : undefined;
  if (!tree || !stateTree.there) return () => {};
  let seen = new Set(tree.failedAmong());
  return listen(tree.revision, () => {
    const now = new Set(tree.failedAmong());
    const others = [...now].filter((ref) => !seen.has(ref));
    stateTree.failing(now, others);
    if (others.length) more?.();
    seen = now;
  });
}
