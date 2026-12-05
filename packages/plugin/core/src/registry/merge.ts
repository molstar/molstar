/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PluginRegistryEntry } from '@molstar/plugin/spec';

/**
 * Combines entries into one entry, for modules whose entry includes the entries of what they use. Lists are
 * concatenated in order and a provider listed by several entries appears once, so the result registers each provider a
 * single time. Any other value (a pass's class in `canvas3d.passes`) is kept as it is: the same from every entry that
 * gives it, else an error.
 */
export function mergeRegistryEntries(...entries: readonly PluginRegistryEntry[]): PluginRegistryEntry {
  return mergeRecords(entries, '') as PluginRegistryEntry;
}

/** A plain object (an entry's group of registries), merged by key; a class or an instance is a value */
function isRecord(v: unknown): boolean {
  if (!v || typeof v !== 'object' || Array.isArray(v)) return false;
  const proto = Object.getPrototypeOf(v);
  return proto === Object.prototype || proto === null;
}

function mergeRecords(records: readonly any[], path: string): any {
  const keys = new Set<string>();
  for (const r of records) for (const k of Object.keys(r)) keys.add(k);

  const out: any = {};
  for (const key of keys) {
    const at = path ? `${path}.${key}` : key;
    const values = records.map((r) => r[key]).filter((v) => v !== undefined);
    if (values.every(Array.isArray)) out[key] = mergeLists(values);
    else if (values.every(isRecord)) out[key] = mergeRecords(values, at);
    else if (values.every((v) => v === values[0])) out[key] = values[0];
    else throw new Error(`'${at}' is given different values by the entries merged.`);
  }
  return out;
}

function mergeLists(lists: readonly any[][]): any[] {
  const out: any[] = [];
  const seen = new Set<any>();
  for (const list of lists) {
    for (const item of list) {
      if (seen.has(item)) continue;
      seen.add(item);
      out.push(item);
    }
  }
  return out;
}
