/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Seq* runtime's pure helpers (plugin › Sequence): the zip check, the origin a Seq* edit's kind maps to, a spec's
// source locations and its complexes. `runtime.ts` uses them.

import type { Node } from '@molstar/core/repr/tree';
import type { StructOrigin } from '../../commands/types.js';

export const isZip = (b: Uint8Array) => b[0] === 0x50 && b[1] === 0x4b && b[2] === 0x03 && b[3] === 0x04;

/**
 * Who made a Seq* edit, as the plugin's origins say it. The plugin has no `agent` origin: an agent's edit runs as the
 * person's, its turn the run's `gesture`, so a turn's edits are one step.
 */
export const originOf = (kind: string): StructOrigin =>
  kind === 'script' || kind === 'link' || kind === 'host' ? kind : 'person';

export const HasScheme = /^[a-z][a-z0-9+.-]*:/i;

/** The locations a spec's sources read (`uri`, `index`), each once: what its open asks the hosts of. */
export function sourceLocations(node: Node, out = new Set<string>()): Set<string> {
  if (node.kind === 'source')
    for (const k of ['uri', 'index'] as const) {
      const v = node.params?.[k];
      if (typeof v === 'string') out.add(v);
    }
  for (const c of node.children ?? []) sourceLocations(c, out);
  return out;
}

/** A SeqViewSpec's complexes, by address (`/data/<id>`), with their names. */
export function complexesOf(root: Node): { address: string; name?: string }[] {
  const out: { address: string; name?: string }[] = [];
  for (const d of root.children ?? []) {
    if (d.kind !== 'data') continue;
    for (const c of d.children ?? []) {
      if (c.kind !== 'complex' || !c.id) continue;
      const name = c.params?.name;
      out.push({ address: `/data/${c.id}`, ...(typeof name === 'string' ? { name } : {}) });
    }
  }
  return out;
}
