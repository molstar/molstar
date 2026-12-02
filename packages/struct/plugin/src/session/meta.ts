/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the story's list reads of a step without the session's codecs and patches (plugin › Session › Snapshots): the
// levels it includes, and each entry's key.

import type { PluginStateSnapshotManager } from '@molstar/plugin/state/manager/snapshots';
import type { SessionLevel } from './types.js';

/** What the plugin keeps beside an engine entry (its `_transientData`): the levels it includes and its form. */
export interface StepMeta {
  readonly include: readonly SessionLevel[];
  readonly form?: 'patch' | 'full';
}

export function stepMeta(e: PluginStateSnapshotManager.Entry): StepMeta {
  const meta = (e._transientData as { step?: StepMeta } | undefined)?.step;
  if (meta) return meta;
  const s = e.snapshot;
  const include: SessionLevel[] = [];
  if (s.data) include.push('data');
  if (s.canvas3d || s.structureComponentManager || s.interactivity) include.push('scene');
  if (s.behaviour) include.push('behaviors');
  if (s.camera) include.push('camera');
  return { include };
}

/** Each entry's key: its own, else `step-<n>`, unique. */
export function stepKeys(entries: readonly { key?: string }[]): string[] {
  const used = new Set(entries.map((e) => e.key).filter((k): k is string => !!k));
  let n = 0;
  return entries.map((e) => {
    if (e.key) return e.key;
    let k: string;
    do k = `step-${++n}`;
    while (used.has(k));
    used.add(k);
    return k;
  });
}
