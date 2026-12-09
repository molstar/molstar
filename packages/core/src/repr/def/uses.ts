/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The uses a def's edit reaches (_spec/definitions.md "Expansion", The uses a def's edit reaches; _spec/patches.md
// "Patches", Change classes): the def's direct referrers found by one walk of the written tree (kept per root), then
// the transitive walk validation and patching share. A holder maps an edit inside a def, classed at its address, to the
// instances by them.

import type { DefinitionsSpec } from '../schema/definitions.js';
import type { Language } from '../schema/index.js';
import { transitiveUses } from '../schema/uses.js';
import { type Address, isAddressAtom, type Node, own, printPattern, resolveRelative } from '../tree/index.js';
import type { ExpandOptions } from './expand.js';
import { usesIn } from './values.js';

/**
 * Each written root's uses by the absolute text of the def they name: the use's address, a slot's by its holder's, one
 * with no address (under an id-less node) by its nearest addressed ancestor's.
 */
const Referrers = new WeakMap<Node, WeakMap<DefinitionsSpec, ReadonlyMap<string, readonly Address[]>>>();

function referrersOf(d: DefinitionsSpec, root: Node): ReadonlyMap<string, readonly Address[]> {
  let byLanguage = Referrers.get(root);
  if (!byLanguage) Referrers.set(root, (byLanguage = new WeakMap()));
  const known = byLanguage.get(d);
  if (known) return known;
  const out = new Map<string, Address[]>();
  const add = (use: Node, holder: Address, self: boolean) => {
    const v = use.params ? own(use.params, d.keys.def) : undefined;
    if (!isAddressAtom(v)) return;
    // a relative def resolves against its use; a use in a slot has no address to resolve it from
    const p = v.pattern.up === undefined ? v.pattern : self ? resolveRelative(v.pattern, holder).pattern : undefined;
    if (!p || p.subtree || p.segments.some((s) => typeof s !== 'string')) return;
    const key = printPattern(p);
    const list = out.get(key);
    if (!list) out.set(key, [holder]);
    else if (list[list.length - 1] !== holder) list.push(holder);
  };
  // `at`: the node's address, or its nearest addressed ancestor's when it has none (_spec/patches.md "Patches", Link
  // integrity: a node without an address is placed by that ancestor); `self`: the node has an address of its own
  const walk = (n: Node, at: Address, self: boolean) => {
    if (n.kind === d.use) add(n, at, self);
    // the uses its values hold (a slot's, an argument's, an override's): by this node's address
    for (const u of usesIn(d, n.params ?? {})) add(u, at, false);
    for (const c of n.children ?? []) {
      const addressed = self && c.id !== undefined;
      walk(c, addressed ? [...at, c.id!] : at, addressed);
    }
  };
  walk(root, [], true);
  byLanguage.set(d, out);
  return out;
}

/**
 * The uses a def's edit reaches (_spec/definitions.md "Expansion", The uses a def's edit reaches): its uses, a use in a
 * slot by its holder's address, one under an id-less node by its nearest addressed ancestor's, then each use inside
 * another def's body that def's, through chains and nested exposed paths, bounded by `maxNesting` levels; each once, in
 * the order found.
 */
export function usesOf(language: Language, root: Node, def: Address, options: ExpandOptions = {}): readonly Address[] {
  const d = language.definitions;
  if (!d) return [];
  const referrers = referrersOf(d, root);
  const bounded =
    options.maxNesting === undefined
      ? language
      : { ...language, definitions: { ...d, maxNesting: options.maxNesting } };
  return transitiveUses(bounded, root, def, (a) => {
    return referrers.get(printPattern({ segments: a, subtree: false })) ?? [];
  });
}
