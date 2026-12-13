/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree rows and its inspector's header share: a live icon and a parent's "some hidden" line.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { For } from '@molstar/ui/dom';
import { inCascade } from './scene-cascade.js';
import type { SceneRow, SceneTreeModel } from './scene-tree.js';

/** An icon that follows its name (a representation's after a type change). */
export function LiveIcon(props: { name: ReadonlyState<string> }) {
  return (
    <For each={derive(props.name, (n) => [n])} by={(n) => n}>
      {(n) => <Icon name={n as IconName} />}
    </For>
  );
}

/** Whether a parent's row draws while something under it is hidden; none outside the cascade (nothing under it). */
export function someHidden(
  model: SceneTreeModel,
  row: SceneRow,
  visible: ReadonlyState<boolean> | undefined,
): ReadonlyState<boolean> | undefined {
  const cascaded = inCascade(row.type === 'node' ? row.kind : undefined, row.type === 'group' ? row.group : undefined);
  const own = visible && cascaded ? model.own(row) : undefined;
  return visible && own ? derive([own, visible], (o, v) => o && !v) : undefined;
}

/** A line with "some hidden" after it while `partly` says so. */
export function withSomeHidden(line: ReadonlyState<string>, partly: ReadonlyState<boolean> | undefined) {
  if (!partly) return line;
  return derive([line, partly], (l, p) => (p ? (l ? `${l} · ${SomeHidden}` : SomeHidden) : l));
}

/** A parent's line while it draws and something under it is hidden. */
const SomeHidden = 'some hidden';
