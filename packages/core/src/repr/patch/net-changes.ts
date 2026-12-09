/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a patch changed, net (_spec/patches.md "Patches", `Changes`): read from the draft the ops left (work.ts), each
// node by where it came from, never by a walk of the old root.

import type { Changes, ParamChange, RemarkChange, Reordered } from '../schema/index.js';
import { type Address, own, printAddress, sameRevision, valuesEqual } from '../tree/index.js';
import { isUnder, sameAddress } from './paths.js';
import type { Where } from './patch.js';
import { remarkChanges } from './remark-ops.js';
import { columnRowsOf } from './rows.js';
import { type Draft, siteKeyOf, type Work } from './work.js';

/** The net difference from the old root to the draft (Applying, the result). */
export function changesOf(work: Work): Changes {
  const made: Address[] = [];
  const params: ParamChange[] = [];
  const children: Address[] = [];
  const moved: { from: Address; to: Address }[] = [];
  const reordered: Reordered[] = [];
  const remarks: RemarkChange[] = [];
  // a ref rewrite no key names (in a node's args, or in a node without an address): its nearest addressed ancestor,
  // with no keys, or `relinked` on that node's entry when it has one
  const below = new Map<string, Address>();
  const walk = (d: Draft, address: Address | undefined, parentMade: boolean, anchor: Address) => {
    if (d.made && !parentMade && address) made.push(address);
    if (d.relocated && d.oldAddress && address && !sameAddress(d.oldAddress, address) && !backHome(d))
      moved.push({ from: d.oldAddress, to: address });
    if (!d.made && d.origin) {
      // a remark op's path into args changes them in remarks only
      let unnamed = d.args !== d.origin.args && !valuesEqual(d.args ?? [], d.origin.args ?? []);
      if (address) remarkChanges(d, work.finalize(d), address, remarks);
      for (const where of ['params', 'custom'] as const) {
        const keys = d.touched?.[where];
        if (!keys) continue;
        const before = d.origin[where];
        const now = d[where];
        const changed: string[] = [];
        for (const k of keys) {
          const [x, y] = [before ? own(before, k) : undefined, now ? own(now, k) : undefined];
          if (!valuesEqual(x, y)) changed.push(k);
          // a set that changed only the remarks inside a value
          else if (address && !sameRevision(x, y)) remarks.push({ at: address, path: [where, k] });
        }
        if (!changed.length) continue;
        const rows = columnRowsOf(d, where, changed.sort());
        const rewritten = rewrittenOnly(d, where, changed);
        if (address)
          params.push({
            at: address,
            keys: changed,
            where,
            ...(rewritten.length ? { rewritten } : {}),
            ...(rows ? { rows } : {}),
          });
        else unnamed = true;
      }
      if (unnamed) below.set(printAddress(anchor), anchor);
      if (address && d.kids && kidsChanged(d)) {
        children.push(address);
        if (keptReordered(d)) reordered.push({ at: address, kind: d.kind });
      }
    }
    if (d.kids)
      for (const k of d.kids) {
        const at = address && k.id !== undefined ? [...address, k.id] : undefined;
        walk(k, at, d.made, at ?? anchor);
      }
  };
  walk(work.root.draft, [], false, []);
  if (below.size) {
    const has = new Map<string, number>();
    for (let i = params.length - 1; i >= 0; i--) has.set(printAddress(params[i].at), i);
    for (const [k, at] of below) {
      const i = has.get(k);
      if (i === undefined) params.push({ at, keys: [], where: 'params' });
      else params[i] = { ...params[i], relinked: true };
    }
  }
  const removed: Address[] = [];
  const collect = (d: Draft, cover: Address | undefined) => {
    let c = cover;
    if (d.oldAddress && !(cover && isUnder(d.oldAddress, cover))) {
      removed.push(d.oldAddress);
      c = d.oldAddress;
    }
    if (d.kids) for (const k of d.kids) collect(k, c);
  };
  for (const g of work.gone) collect(g.draft, g.cover);
  return {
    made,
    params,
    children,
    removed,
    moved,
    ...(reordered.length ? { reordered } : {}),
    ...(remarks.length ? { remarks } : {}),
  };
}

function kidsChanged(d: Draft): boolean {
  const before = d.origin!.children ?? [];
  const now = d.kids!;
  if (before.length !== now.length) return true;
  for (let i = 0; i < now.length; i++) if (now[i].origin !== before[i] || now[i].id !== before[i].id) return true;
  return false;
}

// What change classes read (_spec/patches.md "Patches", Change classes)

/**
 * Whether a relocated draft is back under its own old parent (by lineage: the draft of its old address) with its old
 * id: its address moved with its parent's, so it is no move of its own (`Changes.moved` is net).
 */
function backHome(d: Draft): boolean {
  const old = d.oldAddress!;
  const p = d.parent?.oldAddress;
  return !!p && d.id === old[old.length - 1] && p.length === old.length - 1 && isUnder(old, p);
}

/** The keys among a draft's changed ones no op changed: neither set nor unset (`byOp`) nor written by `set-rows`. */
function rewrittenOnly(d: Draft, where: Where, changed: readonly string[]): string[] {
  return changed.filter((k) => {
    const site = siteKeyOf(where, k);
    return !d.byOp?.has(site) && !d.columnRows?.has(site);
  });
}

/**
 * Whether a draft's kept kids (its origin's children, under it still, renamed or not: their old address one level
 * below its own) are in another relative order than in its origin: read from its kids alone, nothing below them.
 */
function keptReordered(d: Draft): boolean {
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
