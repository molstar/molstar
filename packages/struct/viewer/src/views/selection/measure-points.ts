/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a measurement's row in Scene and its row in Selection share (viewer › Selection › Measure): how the
// measurements are read, a measurement's atoms as a target, and the one whose options Selection is asked to open.

import { State } from '@molstar/core/reactive';
import type { Ref, StructPlugin, StructResult, Target } from '@molstar/struct-plugin';
import type { MeasurementInfo } from '@molstar/struct-plugin/default';

/** The measurements made (`measurement.list`), oldest first; none where the plugin does not measure. */
export async function readMeasurements(plugin: StructPlugin): Promise<readonly MeasurementInfo[] | undefined> {
  if (!plugin.commands.get('measurement.list')) return undefined;
  const commands = plugin.commands as unknown as { run(id: string, args: object): Promise<StructResult> };
  const r = await commands.run('measurement.list', {});
  return r.ok ? (r.value as readonly MeasurementInfo[]) : undefined;
}

/** A measurement's points' atoms as one target (Focus, Select its points). */
export function pointsTarget(m: MeasurementInfo): Target {
  return {
    structures: [...new Set(m.points.map((p) => p.structure))],
    select: { combine: 'union', of: m.points.map((p) => p.target.select) },
  };
}

const wanted = new WeakMap<StructPlugin, State<Ref | undefined>>();

/** The measurement whose options were asked for from elsewhere: Selection's Measure opens them and takes it back. */
export function measurementWanted(plugin: StructPlugin): State<Ref | undefined> {
  let w = wanted.get(plugin);
  if (!w) wanted.set(plugin, (w = new State<Ref | undefined>(undefined)));
  return w;
}
