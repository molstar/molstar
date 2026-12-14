/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { RuntimeContext } from '@molstar/core/task/execution/runtime-context';
import type { ParticleSiteTrace } from '../../model/particles/particle-list.js';
import type { Structure, Unit } from '../../model/structure.js';
import { getPolymerTraceFrames } from '../../props/computed/polymer-trace/frames.js';
import { SecondaryStructureProvider } from '../../props/computed/secondary-structure.js';

/**
 * The trace of `structure`'s polymers for its sites (`ParticleSites.trace`): its units' frames one after the other
 * (`units` of them, all by default), in the structure's frame (its sites' where they are its atoms as they are).
 * Helices as ribbons (a trace is one shape). The secondary structure attached: the file's, else computed
 */
export async function createStructureSiteTrace(
  runtime: RuntimeContext,
  structure: Structure,
  units: ReadonlyArray<Unit> = structure.units,
): Promise<ParticleSiteTrace> {
  await SecondaryStructureProvider.attach({ runtime, assetManager: new DefaultAssetManager() }, structure);
  const all = units.map((unit) => getPolymerTraceFrames(unit, structure, false));
  let count = 0;
  for (const f of all) count += f.count;
  const trace = {
    count,
    positions: new Float32Array(count * 3),
    directions: new Float32Array(count * 3),
    kinds: new Uint8Array(count),
    caps: new Uint8Array(count),
    before: new Uint8Array(count),
    after: new Uint8Array(count),
  };
  let o = 0;
  for (const f of all) {
    trace.positions.set(f.positions.subarray(0, f.count * 3), o * 3);
    trace.directions.set(f.directions.subarray(0, f.count * 3), o * 3);
    trace.kinds.set(f.kinds.subarray(0, f.count), o);
    trace.caps.set(f.caps.subarray(0, f.count), o);
    trace.before.set(f.before.subarray(0, f.count), o);
    trace.after.set(f.after.subarray(0, f.count), o);
    o += f.count;
  }
  return trace;
}
