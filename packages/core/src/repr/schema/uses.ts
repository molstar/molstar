/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Uses read in the written tree (_spec/definitions.md "The surface"; _spec/schema.md "Definitions", The uses of a
// def): the exposed step's resolver for selection, a ref's id path past a use resolved by its def's skeleton (on the
// surface only), and the uses a def's edit reaches, transitively, from the direct referrers a caller gives.

import {
  type Address,
  type FormResolver,
  type Issue,
  isNode,
  issueOf,
  type Node,
  TreeIssues,
  type Value,
} from '../tree/index.js';
import { childById } from '../tree/select.js';
import type { DefResolver } from './definitions.js';
import { maxNestingOf, nameOf } from './definitions.js';
import { SchemaIssues } from './issues.js';
import type { Language } from './language.js';
import { findPath, idsOf, onSurface, type SkeletonNode, Skeletons } from './skeleton.js';

/** What one exposed step names, a use at a time: the use's address, the name, and the node's ids below the use. */
export interface ExposedTarget {
  /** The use's address (a node holding one use in a slot: the holder's). */
  readonly at: Address;
  readonly name: string;
  /** The exposed node's ids from the instance's root: what `Expansion.exposed` maps the ref to below the use. */
  readonly path: Address;
}

/** The uses a node holds in its slots: a node of the use kind in a param, or in a list there. */
function slotUses(n: Node, use: string): Node[] {
  const out: Node[] = [];
  const look = (v: Value) => {
    if (isNode(v) && v.kind === use) out.push(v);
  };
  if (n.params)
    for (const k of Object.keys(n.params)) {
      const v = n.params[k];
      if (Array.isArray(v)) v.forEach(look);
      else look(v);
    }
  return out;
}

/**
 * The resolver of a language's exposed step (`(<exposed> <name>)`, `SelectOptions.resolvers`, by the language's
 * `definitions.exposed`): on a use, or on a node holding one use in a slot (`/host/(exposed tip)`), the node its def
 * exposes under the name. Its result is `{ kind: 'other', type: 'exposed', value }`, `value` one `ExposedTarget` a
 * matched use: the step ends an address (a step after it is `repr.tree.address.resolver`). A matched node that is no
 * use and holds none is passed over (`repr.schema.def.surface` when every one is); a name the def does not expose is
 * `repr.schema.def.surface`; a slot's use naming its def by a relative address `repr.tree.address.relative`; a use
 * whose def is found nowhere `repr.schema.def.unresolved`, a warning, and no target. One selection's steps share the
 * defs' skeletons (by the tree's root).
 */
export function exposedResolver(language: Language, resolve?: DefResolver): FormResolver {
  const shared = new WeakMap<Node, Skeletons>();
  return (input) => {
    const d = language.definitions;
    const fail = (code: 'repr.schema.def.surface' | 'repr.schema.def.unresolved', message: string): Issue =>
      issueOf(SchemaIssues, code, message);
    if (!d) return { issues: [fail('repr.schema.def.surface', 'The language has no definitions')] };
    const name = nameOf(input.form);
    if (name === undefined) return { issues: [fail('repr.schema.def.surface', 'An exposed step names one name')] };
    if (input.prefix.kind !== 'nodes')
      return { issues: [fail('repr.schema.def.surface', 'An exposed step follows a use')] };
    let skeletons = shared.get(input.root);
    if (!skeletons) shared.set(input.root, (skeletons = new Skeletons(language, d, input.root, resolve)));
    const value: ExposedTarget[] = [];
    const issues: Issue[] = [];
    let uses = 0;
    for (const m of input.prefix.matches) {
      const at = idsOf(m.address);
      const holds = m.node.kind === d.use ? [m.node] : slotUses(m.node, d.use);
      if (holds.length !== 1 || !at) continue;
      uses++;
      const use = holds[0];
      // a use in a slot has no address: a relative def there has no holder
      const holder = use === m.node ? at : undefined;
      const found = skeletons.defOf(use, holder, false);
      if ('problem' in found && found.problem === 'relative')
        return {
          issues: [
            issueOf(
              TreeIssues,
              'repr.tree.address.relative',
              'A relative address in content with no address has no holder',
            ),
          ],
        };
      const inst = skeletons.place(use, holder, false);
      if (typeof inst === 'string')
        return { issues: [fail('repr.schema.def.surface', `The use's definition has no instance (${inst})`)] };
      if (inst.unresolved) {
        issues.push(fail('repr.schema.def.unresolved', "The use's definition is found nowhere"));
        continue;
      }
      if (!inst.instance?.exposes.has(name))
        return { issues: [fail('repr.schema.def.surface', 'Not a name the definition exposes')] };
      const path = inst.instance.exposes.get(name);
      if (path && findPath(inst, path)) value.push({ at, name, path });
    }
    if (!uses)
      return { issues: [fail('repr.schema.def.surface', 'An exposed step follows a use, or a node holding one')] };
    return { result: { kind: 'other', type: 'exposed', value }, ...(issues.length ? { issues } : {}) };
  };
}

/** What an id path names in the written tree, read through uses. */
export type ThroughUses =
  /** A written node. */
  | { readonly kind: 'written'; readonly node: Node }
  /** A node of a use's instance on its surface: the use's address and the ids below it. */
  | { readonly kind: 'instance'; readonly use: Address; readonly path: Address; readonly node: SkeletonNode }
  /** A node of a use's instance off its surface (`repr.schema.def.surface`). */
  | { readonly kind: 'surface'; readonly use: Address }
  /** No node: an id missing, a use whose def is found nowhere or has no instance. */
  | { readonly kind: 'none' };

/**
 * An id path read in the written tree, through uses (_spec/definitions.md "The surface", Refs through a use): past a
 * use, its def's skeleton (its `set` applied) on the surface only. What the ref index reads for a ref whose path
 * passes a use; `skeletons` shares the defs' skeletons across lookups of one tree.
 */
export function throughUses(
  language: Language,
  root: Node,
  address: Address,
  resolve?: DefResolver,
  skeletons?: Skeletons,
): ThroughUses {
  const d = language.definitions;
  let n: Node | undefined = root;
  for (let i = 0; i < address.length; i++) {
    if (d && n.kind === d.use && i > 0) {
      const use = address.slice(0, i);
      const s = skeletons ?? new Skeletons(language, d, root, resolve);
      const inst = s.place(n, use, false);
      if (typeof inst === 'string' || inst.unresolved) return { kind: 'none' };
      const path = address.slice(i);
      const x = findPath(inst, path);
      if (!x) return { kind: 'none' };
      return onSurface(inst, path) ? { kind: 'instance', use, path, node: x } : { kind: 'surface', use };
    }
    n = childById(n, address[i]);
    if (!n) return { kind: 'none' };
  }
  return { kind: 'written', node: n };
}

/** The address of the def whose body holds a node at `address` (the nearest), or undefined. */
export function enclosingDef(language: Language, root: Node, address: Address): Address | undefined {
  const d = language.definitions;
  if (!d) return undefined;
  let n: Node | undefined = root;
  let found: Address | undefined;
  for (let i = 0; i < address.length - 1 && n; i++) {
    n = childById(n, address[i]);
    if (n?.kind === d.def) found = address.slice(0, i + 1);
  }
  return found;
}

/**
 * The uses a def's edit reaches (_spec/schema.md "Definitions", The uses of a def): its direct referrers (`referrers`,
 * the ref index's or a walk's: a use in a slot by its holder's address), then, for each that sits in another def's
 * body, that def's, and so on through chains and nested exposed paths; bounded by the language's `maxNesting` levels.
 * Each use once, in the order found.
 */
export function transitiveUses(
  language: Language,
  root: Node,
  def: Address,
  referrers: (def: Address) => readonly Address[],
): Address[] {
  const d = language.definitions;
  if (!d) return [];
  const max = maxNestingOf(d);
  const out: Address[] = [];
  const seen = new Set<string>();
  const defs = new Set<string>([def.join('/')]);
  let level: Address[] = [def];
  for (let depth = 0; depth < max && level.length; depth++) {
    const next: Address[] = [];
    for (const x of level)
      for (const u of referrers(x)) {
        const key = u.join('/');
        if (seen.has(key)) continue;
        seen.add(key);
        out.push(u);
        const outer = enclosingDef(language, root, u);
        if (outer && !defs.has(outer.join('/'))) {
          defs.add(outer.join('/'));
          next.push(outer);
        }
      }
    level = next;
  }
  return out;
}
