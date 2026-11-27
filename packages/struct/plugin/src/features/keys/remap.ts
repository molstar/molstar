/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A person's remap as the keys behavior's update, and the person's remaps read back (plugin › Keys): what Help's Change
// keys runs and resets. A module of its own, so a
// view's lazy chunk takes it without the keys feature (the start budget).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { KeyTable } from '../../behaviors/types.js';

/** The keys behavior's id (`KeysBehaviorId`), here as well: this module reaches no code of the keys feature. */
const Keys = 'core.behavior.keys';

/**
 * A person's remap as `behavior.update`'s args (plugin › Keys): per command, keys (written with `mod`), `null` (none), or
 * `undefined` (the person's entry gone, the layer below shows again). Help's Change, Add, Clear, Reset and Reset all are
 * each one `update` of origin `person`.
 */
export function remapUpdate(entries: Readonly<Record<string, readonly string[] | null | undefined>>): {
  id: string;
  params: { table: KeyTable };
} {
  const table: Record<string, string | readonly string[] | null | undefined> = {};
  for (const [command, keys] of Object.entries(entries)) table[command] = keys?.length === 1 ? keys[0] : keys;
  return { id: Keys, params: { table: table as KeyTable } };
}

const NoTable: KeyTable = {};

/**
 * The person's remaps: the keys behavior's person layer of its table, as kept in `settings` (`behaviors`), what Help's
 * Reset takes back. Empty without a settings store composed.
 */
export function personKeys(settings: SettingsLike | undefined): ReadonlyState<KeyTable> {
  if (!settings?.ids.includes('behaviors')) return new State(NoTable).asReadonly;
  return derive(settings.group('behaviors'), (v) => {
    const t = (v[Keys] as { params?: { table?: unknown } } | undefined)?.params?.table;
    return t && typeof t === 'object' && !Array.isArray(t) ? (t as KeyTable) : NoTable;
  });
}

/** What `personKeys` reads of `models.settings`. */
export interface SettingsLike {
  readonly ids: readonly string[];
  group(area: string): ReadonlyState<Readonly<Record<string, unknown>>>;
}
