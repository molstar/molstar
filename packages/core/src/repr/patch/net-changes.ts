/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a patch changed, net (_spec/patches.md "Patches", `Changes`): read from the draft the ops left (work.ts), each
// node by where it came from, never by a walk of the old root.

import type { Changes, ChildPlace, ParamChange, RemarkChange, Reordered } from '../schema/index.js';
import { type Address, own, printAddress, sameRevision, type TreePath, valuesEqual } from '../tree/index.js';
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
  // children with no id made and removed, by place (_spec/patches.md "Patches", Net changes)
  const madeChildren: ChildPlace[] = [];
  const removedChildren: ChildPlace[] = [];
  // a ref rewrite no key names (in a node's args, or in a node without an address): its nearest addressed ancestor,
  // with no keys, or `relinked` on that node's entry when it has one
  const below = new Map<string, Address>();
  // `rel`: the path from `anchor` to a node with no address (its children's indices in the new root)
  const walk = (d: Draft, address: Address | undefined, parentMade: boolean, anchor: Address, rel: TreePath) => {
    if (d.made && !parentMade && address) made.push(address);
    if (d.relocated && d.oldAddress && address && !sameAddress(d.oldAddress, address) && !backHome(d))
      moved.push({ from: d.oldAddress, to: address });
    if (!d.made && d.origin) {
      // a remark op's path into args changes them in remarks only
      let unnamed = d.args !== d.origin.args && !valuesEqual(d.args ?? [], d.origin.args ?? []);
      if (address) remarkChanges(d, work.finalize(d), address, remarks);
      else if (d.remarkPaths || d.remarks !== d.origin.remarks)
        remarkChanges(d, work.finalize(d), anchor, remarks, rel);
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
      d.kids.forEach((k, i) => {
        const at = address && k.id !== undefined ? [...address, k.id] : undefined;
        if (address && !d.made && k.id === undefined) {
          // a child with no id inserted here, or moved here from another parent (by lineage): made at its index
          const from = !k.made && k.origin && k.home !== d ? oldPlace(k) : undefined;
          if (k.made || from) madeChildren.push({ at: address, index: i });
          if (from) removedChildren.push(from);
        }
        walk(k, at, d.made, at ?? anchor, at ? [] : [...rel, 'children', i]);
      });
  };
  walk(work.root.draft, [], false, [], []);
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
    } else if (d.id === undefined && !d.made && d.origin) {
      // a child with no id of the old root taken out: at its old parent's address and its old index, unless what
      // covers it was taken out whole
      const from = oldPlace(d);
      if (from && !(cover && isUnder(from.at, cover))) removedChildren.push(from);
    }
    if (d.kids) for (const k of d.kids) collect(k, c);
  };
  for (const g of work.gone) collect(g.draft, g.cover);
  // by place in the old root: its parents' addresses, then the indices
  if (removedChildren.length > 1)
    removedChildren.sort((x, y) => cmp(printAddress(x.at), printAddress(y.at)) || x.index - y.index);
  return {
    made,
    params,
    children,
    removed,
    moved,
    ...(reordered.length ? { reordered } : {}),
    ...(remarks.length ? { remarks } : {}),
    ...(madeChildren.length ? { madeChildren } : {}),
    ...(removedChildren.length ? { removedChildren } : {}),
  };
}

/** A child's place in the old root by lineage: its old parent's address and its index there. */
function oldPlace(d: Draft): ChildPlace | undefined {
  const at = d.home?.oldAddress;
  return at && d.home!.origin === d.home!.base ? { at, index: d.homeIndex } : undefined;
}

/** Whether a draft's kids are other than its origin's children: by lineage, each at its index as first read. */
function kidsChanged(d: Draft): boolean {
  const before = d.origin!.children ?? [];
  const now = d.kids!;
  if (before.length !== now.length) return true;
  for (let i = 0; i < now.length; i++) {
    const k = now[i];
    if (k.home !== d || k.homeIndex !== i || !k.origin || k.id !== before[i].id) return true;
  }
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
 * Whether a draft's kept kids (its origin's children by lineage, under it still, renamed or not, with an id or none)
 * are in another relative order than in its origin: read from its kids alone, nothing below them.
 */
function keptReordered(d: Draft): boolean {
  let last = -1;
  for (const k of d.kids!) {
    if (k.home !== d || !k.origin) continue;
    if (k.homeIndex < last) return true;
    last = k.homeIndex;
  }
  return false;
}

const cmp = (a: string, b: string) => (a < b ? -1 : a > b ? 1 : 0);
