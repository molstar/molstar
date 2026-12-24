/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A unit's unobserved positions (_spec/commands.md "Configuration", `selection.unobserved`): what its `observed` runs
// leave out of its positions, read from the static model.

import type { StaticModel } from '@molstar/seq-core/resolve';

/** A unit's unobserved positions as ranges `[start, end, …]` on its own positions; undefined: none, or no unit. */
export function unobservedRanges(model: StaticModel, system: string): readonly number[] | undefined {
  const u = model.molecular.units.get(system);
  const obs = u?.observed;
  if (!u || !obs) return undefined;
  const length = u.end === undefined ? undefined : u.end - u.start;
  const out: number[] = [];
  let at = 0;
  for (let i = 0; i + 1 < obs.length; i += 2) {
    if (obs[i] > at) out.push(at, obs[i]);
    at = obs[i + 1];
  }
  if (length !== undefined && length > at) out.push(at, length);
  return out.length ? out : undefined;
}

/** Whether a unit's position is in its unobserved ranges. */
export function isUnobserved(ranges: readonly number[] | undefined, position: number): boolean {
  if (!ranges || Number.isNaN(position)) return false;
  for (let i = 0; i + 1 < ranges.length; i += 2) if (position >= ranges[i] && position < ranges[i + 1]) return true;
  return false;
}
