/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a theme's `in` and `within` clauses point (_spec/themes-and-queries.md "Themes", Forms): their address read as any
// address is, its positions carried onto the system of the layer's marks by the model's maps.

import { HalfOpenRanges } from '@molstar/core/data/int/half-open-ranges';
import { locationOfResult, type QueryModel, resolveAddressIn } from '@molstar/seq-core/query';
import { type Overlay, overlayQueryModel, projectRanges, type StaticModel } from '@molstar/seq-core/resolve';

/** Ranges `[start, end, …]` on a system by an address; undefined where the address names no positions held there. */
export type LocateInTheme = (address: string, system: string) => readonly number[] | undefined;

/** Read once a model and what its sources brought: a layout asks again on every frame, and compares by identity. */
const Read = new WeakMap<QueryModel, Map<string, Map<string, readonly number[] | undefined>>>();

export function themeLocations(model: StaticModel, overlay: Overlay): LocateInTheme {
  return (address, system) => {
    const query = overlayQueryModel(model, overlay);
    let byAddress = Read.get(query);
    if (!byAddress) Read.set(query, (byAddress = new Map()));
    let bySystem = byAddress.get(address);
    if (!bySystem) byAddress.set(address, (bySystem = new Map()));
    if (!bySystem.has(system)) bySystem.set(system, read(model, query, address, system));
    return bySystem.get(system);
  };
}

function read(model: StaticModel, query: QueryModel, address: string, system: string): number[] | undefined {
  const { result, complete } = resolveAddressIn(model.spec, query, address);
  if (!result || !complete) return undefined;
  const located = locationOfResult(model.spec, query, result);
  // (items still to be read by region: colored by the ones held, a mark would change its color with the zoom)
  if (!located.complete) return undefined;
  const out: number[] = [];
  let reached = !located.location.parts.length;
  for (const part of located.location.parts) {
    if (part.system === system) out.push(...part.ranges);
    else {
      const path =
        model.systems.has(part.system) && model.systems.has(system) ? model.path(part.system, system).path : undefined;
      if (!path) continue;
      out.push(...projectRanges(path, part.ranges, []));
    }
    reached = true;
  }
  return reached ? [...HalfOpenRanges.normalize(out)] : undefined;
}
