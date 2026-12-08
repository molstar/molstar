/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/README.md "Patches", Change classes): what the draft records of a patch's net changes for
// them (`Changes.reordered`, `ParamChange.rewritten`), read from the drafts the ops touched, never from a walk of the
// tree.

import type { Where } from './patch.js';
import { type Draft, isUnder, siteKeyOf } from './work.js';

/** The keys among a draft's changed ones no op changed: neither set nor unset (`byOp`) nor written by `set-rows`. */
export function rewrittenOnly(d: Draft, where: Where, changed: readonly string[]): string[] {
  return changed.filter((k) => {
    const site = siteKeyOf(where, k);
    return !d.byOp?.has(site) && !d.columnRows?.has(site);
  });
}

/**
 * Whether a draft's kept kids (its origin's children, under it still, renamed or not: their old address one level
 * below its own) are in another relative order than in its origin: read from its kids alone, nothing below them.
 */
export function keptReordered(d: Draft): boolean {
  const old = d.oldAddress;
  if (!old) return false;
  let position: Map<string, number> | undefined;
  let last = -1;
  for (const k of d.kids!) {
    const o = k.oldAddress;
    if (!o || o.length !== old.length + 1 || !isUnder(o, old)) continue;
    if (!position) {
      position = new Map();
      const before = d.origin!.children ?? [];
      for (let i = 0; i < before.length; i++) {
        const id = before[i].id;
        if (id !== undefined && !position.has(id)) position.set(id, i);
      }
    }
    const i = position.get(o[o.length - 1]);
    if (i === undefined) continue;
    if (i < last) return true;
    last = i;
  }
  return false;
}
