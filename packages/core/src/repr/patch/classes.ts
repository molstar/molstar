/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/README.md "Patches", Change classes): what kind of change a patch made, read from its net
// `Changes` alone, in time proportional to them, so every holder reads the same classes; and what the draft records
// for them (`Changes.reordered`, `ParamChange.rewritten`), from the drafts the ops touched, never a walk of the tree.

import type { Changes, ColumnRows, Language } from '../schema/index.js';
import type { Address } from '../tree/index.js';
import type { Where } from './patch.js';
import { type Draft, isUnder, sameAddress, siteKeyOf } from './work.js';

/** What kind of change: what a holder redoes for it. */
export type ChangeClass = 'structural' | 'value' | 'relink' | 'rename' | 'reparent' | 'order' | 'remark';

export interface ClassedChange {
  readonly class: ChangeClass;
  /** The node: in the new root, but a removed one's at its old address. */
  readonly at: Address;
  /** A rename's or a reparent's old address. */
  readonly was?: Address;
  /** A value's or a relink's keys (a relink of a ref no key names, in args or a node without an address: none). */
  readonly keys?: readonly string[];
  readonly where?: Where;
  /** A value change's columns a `set-rows` alone wrote, with their rows (`ParamChange.rows`). */
  readonly rows?: readonly ColumnRows[];
}

export interface ClassifyOptions {
  /** Its `KindSpec.ordered` kinds make a reorder under them structural; without it, a reorder is `order`. */
  readonly language?: Language;
}

/**
 * The classes of a patch's net changes: `structural` for each node made and each removed (its old address) and a
 * reorder under an ordered kind; `value` for the keys an op changed, `relink` for those only a ref rewrite changed
 * (never one key in both); `rename` and `reparent` for each move, by whether the old parent (followed through its own
 * moves) is the new one; `order` for each reorder; `remark` once a node whose remarks changed. One entry a node, class
 * and `where`, in that order; a parent in `children` only for its children's sake has none.
 */
export function classifyChanges(changes: Changes, options: ClassifyOptions = {}): readonly ClassedChange[] {
  const out: ClassedChange[] = [];
  for (const at of changes.made) out.push({ class: 'structural', at });
  for (const at of changes.removed) out.push({ class: 'structural', at });
  for (const p of changes.params) {
    const { at, where } = p;
    // a rewrite no key names: its anchor, no keys (ParamChange)
    if (!p.keys.length) {
      out.push({ class: 'relink', at, keys: p.keys, where });
      continue;
    }
    const rewritten = p.rewritten?.length ? new Set(p.rewritten) : undefined;
    const keys = rewritten ? p.keys.filter((k) => !rewritten.has(k)) : p.keys;
    if (keys.length) out.push({ class: 'value', at, keys, where, ...(p.rows ? { rows: p.rows } : {}) });
    if (rewritten) out.push({ class: 'relink', at, keys: p.rewritten!, where });
  }
  if (changes.moved.length) {
    const moved = new Map<string, Address>();
    for (const m of changes.moved) moved.set(keyOf(m.from), m.to);
    const removed = changes.removed.length ? new Set(changes.removed.map(keyOf)) : undefined;
    const made = changes.made.length ? new Set(changes.made.map(keyOf)) : undefined;
    for (const m of changes.moved) {
      const was = followed(m.from.slice(0, -1), moved, removed);
      // the same parent: its old address followed is the new one, and nothing above it was made over (a parent
      // replaced is itself, by lineage; one inside a replaced node's new content is another)
      const same = !!was && sameAddress(was, m.to.slice(0, -1)) && !(made && madeAbove(was, made));
      out.push({ class: same ? 'rename' : 'reparent', at: m.to, was: m.from });
    }
  }
  const kinds = options.language?.kinds;
  for (const r of changes.reordered ?? []) {
    const ordered = !!kinds && Object.hasOwn(kinds, r.kind) && kinds[r.kind].ordered === true;
    out.push({ class: ordered ? 'structural' : 'order', at: r.at });
  }
  if (changes.remarks?.length) {
    const seen = new Set<string>();
    for (const { at } of changes.remarks) {
      const k = keyOf(at);
      if (seen.has(k)) continue;
      seen.add(k);
      out.push({ class: 'remark', at });
    }
  }
  return out;
}

/** An address as one string (ids never hold NUL). */
const keyOf = (a: Address) => a.join('\u0000');

/** Whether a node strictly above `a` was made (inserted or replaced). */
function madeAbove(a: Address, made: Set<string>): boolean {
  for (let n = 0; n < a.length; n++) if (made.has(keyOf(a.slice(0, n)))) return true;
  return false;
}

/**
 * An old root's address in the new root, through the moves of its nearest moved ancestor (or itself); undefined when
 * it, or an ancestor nearer than any move, was removed.
 */
function followed(a: Address, moved: Map<string, Address>, removed: Set<string> | undefined): Address | undefined {
  for (let n = a.length; n > 0; n--) {
    const k = keyOf(n === a.length ? a : a.slice(0, n));
    const to = moved.get(k);
    if (to) return n === a.length ? to : [...to, ...a.slice(n)];
    if (removed?.has(k)) return undefined;
  }
  return a;
}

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
