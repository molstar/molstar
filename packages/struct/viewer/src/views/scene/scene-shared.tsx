/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree rows and its inspector's header share: a parent's "some hidden" line.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { inCascade } from './scene-cascade.js';
import { isEntitiesRow } from './scene-labels.js';
import type { SceneRow, SceneTreeModel } from './scene-tree.js';

/**
 * Whether a parent's row draws while something under it is hidden, an Entities row's while some of its atoms are; none for
 * the rest (nothing under them).
 */
export function someHidden(
  model: SceneTreeModel,
  row: SceneRow,
  visible: ReadonlyState<boolean> | undefined,
): ReadonlyState<boolean> | undefined {
  const cascaded = inCascade(row.type === 'node' ? row.kind : undefined, row.type === 'group' ? row.group : undefined);
  const part = cascaded || (row.type === 'node' && isEntitiesRow(row.kind!));
  const own = visible && part ? model.own(row) : undefined;
  return visible && own ? derive([own, visible], (o, v) => o && !v) : undefined;
}

/** A line with "some hidden" after it while `partly` says so. */
export function withSomeHidden(line: ReadonlyState<string>, partly: ReadonlyState<boolean> | undefined) {
  if (!partly) return line;
  return derive([line, partly], (l, p) => (p ? (l ? `${l} · ${SomeHidden}` : SomeHidden) : l));
}

/** A parent's line while it draws and something under it is hidden. */
const SomeHidden = 'some hidden';
