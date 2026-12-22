/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CategoryColumn, parseAddress, type Segment, type Value } from '@molstar/core/repr/tree';
import type { StaticModel } from './model.js';
import type { Overlay, OverlayNode } from './overlay.js';

// What a person reads for an item system (_spec/resolve.md "Overlay", Item systems): never what anything is looked up
// by (`SystemEntry.name` is what a nested source knows the item by, `itemAddress` its address).

/** The sources whose held coding nodes have an item of each id, a node each (one source twice: two of its nodes). */
const Ids = new WeakMap<Overlay, Map<string, string[]>>();

function sourcesOf(overlay: Overlay, id: string): readonly string[] {
  let byId = Ids.get(overlay);
  if (!byId) {
    Ids.set(overlay, (byId = new Map()));
    for (const n of overlay.nodes) {
      const ids = n.kind === 'ranges' && n.node.params?.map === 'codon' ? rowsOf(n)?.id : undefined;
      if (!(ids instanceof CategoryColumn)) continue;
      const own = new Set<string>();
      for (let i = 0; i < ids.length; i++) {
        const v = ids.get(i);
        if (v !== null && v !== undefined) own.add(v);
      }
      for (const v of own) {
        const at = byId.get(v);
        if (at) at.push(n.source);
        else byId.set(v, [n.source]);
      }
    }
  }
  return byId.get(id) ?? [];
}

const rowsOf = (n: OverlayNode) => n.node.params?.rows as Record<string, Value> | undefined;

/** A source's name: its id in the spec, a nested one's its node's key. */
function sourceName(address: string): string {
  const last = lastOf(address);
  return typeof last === 'string' ? last : String(last?.params?.key ?? address);
}

function lastOf(address: string): Segment | undefined {
  const s = parseAddress(address).pattern?.segments;
  return s?.[s.length - 1];
}

/**
 * An item system's words (undefined: `address` is none held): its id; where another held item, or a sequence of the
 * spec, has the same one, its source's name beside it (`T1 (genes)`), or its place on its target where the other is of
 * its own source. An item with no id: its row's `label`, else what it is and where, `protein (chr17 101–900)`. By its
 * place and not a count: a source's nodes come and go with the region read, and a count would move with them.
 */
export function itemWords(
  model: StaticModel,
  overlay: Overlay,
  address: string,
  /** A place on a system in words (`chr17 101–900`). */
  place: (system: string, start: number, end: number) => string,
): string | undefined {
  const system = overlay.system(address);
  const last = lastOf(address);
  if (!system || last === undefined || typeof last === 'string' || last.kind !== 'item') return undefined;
  const n = overlay.node(address.slice(0, address.lastIndexOf('/(item ')));
  const target = n && overlay.annotation(n.address)?.target;
  const rows = n && rowsOf(n);
  if (!n || !rows || target === undefined) return system.name;
  const id = last.params?.id;
  const start = rows.start as ArrayLike<number>;
  const end = rows.end as ArrayLike<number>;
  if (typeof id === 'number') {
    const { label: of } = rows;
    const label = of instanceof CategoryColumn ? of.get(id) : Array.isArray(of) ? of[id] : undefined;
    return typeof label === 'string' && label ? label : `protein (${place(target, start[id], end[id])})`;
  }
  const sources = sourcesOf(overlay, system.name);
  let named = sources.length > 1;
  if (!named) for (const s of model.systems.values()) if (s.name === system.name) named = true;
  if (!named) return system.name;
  if (sources.filter((s) => s === n.source).length < 2) return `${system.name} (${sourceName(n.source)})`;
  let lo = Number.POSITIVE_INFINITY;
  let hi = Number.NEGATIVE_INFINITY;
  const ids = rows.id as CategoryColumn;
  for (let i = 0; i < start.length; i++) {
    if (ids.get(i) !== system.name) continue;
    lo = Math.min(lo, start[i]);
    hi = Math.max(hi, end[i]);
  }
  return `${system.name} (${place(target, lo, hi)})`;
}
