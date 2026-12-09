/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/patches.md "Patches", Change classes): what kind of change a patch made, read from its net
// `Changes` alone, in time proportional to them, so every holder reads the same classes (the draft records what they
// read: `Changes.reordered`, `ParamChange.rewritten`, work.ts).

import type { Changes, ColumnRows, Language } from '../schema/index.js';
import type { Address } from '../tree/index.js';
import type { Where } from './patch.js';
import { sameAddress } from './paths.js';

/** What kind of change: what a holder redoes for it. */
export type ChangeClass = 'structural' | 'value' | 'relink' | 'rename' | 'reparent' | 'order' | 'remark';

export interface ClassedChange {
  readonly class: ChangeClass;
  /** The node: in the new root, but a removed one's at its old address. */
  readonly at: Address;
  /** A rename's or a reparent's old address; a structural entry's of a node replaced and moved. */
  readonly was?: Address;
  /** A structural entry of a node removed: `at` its old root's address (another node may be at that path now). */
  readonly removed?: true;
  /**
   * A value's or a relink's keys; a relink of refs no key names (in args or a node without an address): none, and no
   * `where`.
   */
  readonly keys?: readonly string[];
  readonly where?: Where;
  /** A value change's columns a `set-rows` alone wrote, with their rows (`ParamChange.rows`). */
  readonly rows?: readonly ColumnRows[];
  /**
   * A structural entry of a child with no id made or removed: `at` its parent's address, `child` its index (the new
   * root's when made, the old root's when removed).
   */
  readonly child?: number;
}

export interface ClassifyOptions {
  /** Its `KindSpec.ordered` kinds make a reorder under them structural; without it, a reorder is `order`. */
  readonly language?: Language;
}

/**
 * The classes of a patch's net changes: `structural` for each node made (one replaced and moved with `was`, no move of
 * its own), each removed (`removed`, at its old address), each child with no id made or removed (at its parent, with
 * `child` its index) and a reorder under an ordered kind; `value` for the keys an
 * op changed, `relink` for those only a ref rewrite changed (never one key in both) and a keyless one for refs no key
 * names; `rename` and `reparent` for each move, by whether the old parent (followed through its own moves) is the new
 * one; `order` for each reorder; `remark` once a node whose remarks changed. One entry a node, class and `where`, in
 * that order; a parent in `children` only for its children's sake has none.
 */
export function classifyChanges(changes: Changes, options: ClassifyOptions = {}): readonly ClassedChange[] {
  const out: ClassedChange[] = [];
  // a node replaced and moved: one structural entry with where it was (a holder drops the old and rebuilds once)
  const movedTo = changes.made.length && changes.moved.length ? new Map<string, Address>() : undefined;
  if (movedTo) for (const m of changes.moved) movedTo.set(keyOf(m.to), m.from);
  const folded = new Set<string>();
  for (const at of changes.made) {
    const was = movedTo?.get(keyOf(at));
    if (was) folded.add(keyOf(at));
    out.push({ class: 'structural', at, ...(was ? { was } : {}) });
  }
  // a child with no id made: structural at its parent, by its index in the new root (a holder rebuilds one item)
  for (const c of changes.madeChildren ?? []) out.push({ class: 'structural', at: c.at, child: c.index });
  for (const at of changes.removed) out.push({ class: 'structural', at, removed: true });
  // and removed: by its index in the old root
  for (const c of changes.removedChildren ?? [])
    out.push({ class: 'structural', at: c.at, removed: true, child: c.index });
  for (const p of changes.params) {
    const { at, where } = p;
    const rewritten = p.rewritten?.length ? new Set(p.rewritten) : undefined;
    const keys = rewritten ? p.keys.filter((k) => !rewritten.has(k)) : p.keys;
    if (keys.length) out.push({ class: 'value', at, keys, where, ...(p.rows ? { rows: p.rows } : {}) });
    if (rewritten) out.push({ class: 'relink', at, keys: p.rewritten!, where });
    // a rewrite no key names (ParamChange): its anchor, no keys and no `where`
    if (!p.keys.length || p.relinked) out.push({ class: 'relink', at, keys: [] });
  }
  if (changes.moved.length) {
    const moved = new Map<string, Address>();
    for (const m of changes.moved) moved.set(keyOf(m.from), m.to);
    const removed = changes.removed.length ? new Set(changes.removed.map(keyOf)) : undefined;
    const made = changes.made.length ? new Set(changes.made.map(keyOf)) : undefined;
    for (const m of changes.moved) {
      if (folded.has(keyOf(m.to))) continue;
      const f = followed(m.from.slice(0, -1), moved, removed);
      // the same parent: its old address followed is the new one, and nothing between it and the move that took it
      // there was made over (a parent replaced is itself, by lineage; one inside a replaced node's new content is
      // another; what sits above the move's new address says nothing of the parent)
      const same = !!f && sameAddress(f.address, m.to.slice(0, -1)) && !(made && madeAbove(f.address, f.depth, made));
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
function keyOf(a: Address) {
  return a.join('\u0000');
}

/** Whether a node strictly above `a` and below its first `depth` ids was made (inserted or replaced). */
function madeAbove(a: Address, depth: number, made: Set<string>): boolean {
  for (let n = depth + 1; n < a.length; n++) if (made.has(keyOf(a.slice(0, n)))) return true;
  return false;
}

/**
 * An old root's address in the new root, through the moves of its nearest moved ancestor (or itself), with the length
 * of that move's new address (0 when none moved); undefined when it, or an ancestor nearer than any move, was removed.
 */
function followed(
  a: Address,
  moved: Map<string, Address>,
  removed: Set<string> | undefined,
): { readonly address: Address; readonly depth: number } | undefined {
  for (let n = a.length; n > 0; n--) {
    const k = keyOf(n === a.length ? a : a.slice(0, n));
    const to = moved.get(k);
    if (to) return { address: n === a.length ? to : [...to, ...a.slice(n)], depth: to.length };
    if (removed?.has(k)) return undefined;
  }
  return { address: a, depth: 0 };
}
