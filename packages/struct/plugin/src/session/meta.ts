/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the story's list reads of a step without the session's codecs and patches (plugin › Session › Snapshots): the
// levels it includes, and each entry's key.

import type { PluginStateSnapshotManager } from '@molstar/engine/state/manager/snapshots';
import type { SessionLevel } from './types.js';

/** What the plugin keeps beside an engine entry (its `_transientData`): the levels it includes and its form. */
export interface StepMeta {
  readonly include: readonly SessionLevel[];
  readonly form?: 'patch' | 'full';
  /** Its structures' numbers when it was saved, by ref (plugin › Scene › Numbers). */
  readonly numbers?: Readonly<Record<string, number | string>>;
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

/**
 * Each entry's key, unique: its own, else `step-<n>`. Of two under one key the first keeps it (a `#key` link goes there)
 * and the later one gets `<key>-<n>` from 2.
 */
export function stepKeys(entries: readonly { key?: string }[]): string[] {
  const used = new Set(entries.map((e) => e.key).filter((k): k is string => !!k));
  const given = new Set<string>();
  // (where the numbers of a key given again go on)
  const next = new Map<string, number>();
  let n = 0;
  return entries.map((e) => {
    if (e.key) {
      let own = e.key;
      let i = next.get(e.key) ?? 2;
      for (; given.has(own) || (own !== e.key && used.has(own)); i++) own = `${e.key}-${i}`;
      next.set(e.key, i);
      given.add(own);
      return own;
    }
    let k: string;
    do k = `step-${++n}`;
    while (used.has(k));
    used.add(k);
    return k;
  });
}
