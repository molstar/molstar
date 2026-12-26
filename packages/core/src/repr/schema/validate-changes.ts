/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Validation of what a change introduced (_spec/patches.md "Patches", Validation): the made, changed and moved nodes
// and the child lists a change touched, never the rest of the tree.

import { type Issue, type Node, own, type TreePath } from '../tree/index.js';
import { isUnder } from '../tree/address.js';
import { childIndex } from '../tree/select.js';
import type { Changes } from './changes.js';
import { checker, extensionNode, foreignKey, type ValidateOptions } from './checker.js';
import type { Language } from './language.js';
import { writtenRows } from './rows.js';
import { unknownName } from './type-names.js';
import { bodyAt } from './validate-defs.js';

/** A node found by address: its step path from the root, and its parent (none for the root). */
export interface Located {
  readonly node: Node;
  readonly parent: Node | undefined;
  readonly path: TreePath;
}

/** A node by address: its step path from the root and its parent. */
export function locate(root: Node, address: readonly string[]): Located | undefined {
  let node = root;
  let parent: Node | undefined;
  const path: (string | number)[] = [];
  for (const id of address) {
    const i = childIndex(node.children, id);
    if (i < 0) return undefined;
    parent = node;
    node = node.children![i];
    path.push('children', i);
  }
  return { node, parent, path };
}

const addressKey = (a: readonly string[]) => a.join('/');

/**
 * The issues a change introduced, and only those (_spec/patches.md "Patches", Validation). `root` is the new root,
 * `changes` the net difference that made it. A made node is checked whole (its subtree, its parent rule, a root's
 * kind); a node whose params changed, for the changed keys and that no unset key is required; a moved node, for its
 * parent rule; a parent whose child list changed, for the uniqueness of the ids the change brought into it. Nothing
 * else is read, so an error present before the change is not reported again.
 */
export function validateChanges(
  language: Language,
  root: Node,
  changes: Changes,
  options: ValidateOptions = {},
): Issue[] {
  const c = checker(language, options);
  // under a kind the language lacks there is no parent rule, as `validate` reads it
  const kindOf = (n: Node | undefined) => (n && own(language.kinds, n.kind) ? n.kind : undefined);
  const made = changes.made;
  const inMade = (a: readonly string[]) => made.some((m) => isUnder(a, m));
  const d = language.definitions;
  const defs = c.defs(language);
  c.setTree(root);
  // a check inside a body runs in it (holes, relative refs); a body root has no parent rule (read at each use)
  const within = (a: readonly string[], f: () => void) => c.inBody(bodyAt(language, root, a), f);
  const parentOf = (at: Located) => (d && at.parent?.kind === d.def ? undefined : kindOf(at.parent));
  // read in the language, as `validate` reads a node's params: a hole in a body is checked by its parameter
  c.run(() => c.inLanguage(language, () => changed()));
  return c.issues;

  function changed() {
    for (const a of made) {
      const at = locate(root, a);
      if (!at) continue;
      c.at(at.path, a, () =>
        within(a, () => {
          if (!at.parent && at.node.kind !== language.root)
            c.report('repr.schema.root.kind', `The root must be a ${language.root}`, undefined, 'kind');
          c.node(language, at.node, parentOf(at), [...a]);
        }),
      );
    }
    // the defs whose params or custom data changed: their own values bounded again, as expansion counts them
    const bounded = new Map<string, { readonly at: Located; readonly address: readonly string[]; said: boolean }>();
    for (const change of changes.params) {
      if (inMade(change.at)) continue;
      if (defs) {
        const at = locate(root, change.at);
        const k = addressKey(change.at);
        if (at?.node.kind === d!.def && !bounded.has(k)) bounded.set(k, { at, address: change.at, said: false });
      }
      if (change.where !== 'params') continue;
      const at = locate(root, change.at);
      const spec = at && own(language.kinds, at.node.kind);
      if (!at || !spec) continue; // an extension's kind: its params are not checked
      // a use is checked whole (its keys are read by its def); a def's parameters and a body root's names by role
      if (defs && at.node.kind === d!.use) {
        c.at(at.path, change.at, () => within(change.at, () => defs.use(at.node, parentOf(at), spec)));
        continue;
      }
      const body = defs ? bodyAt(language, root, change.at) : undefined;
      const role = (k: string) =>
        (at.node.kind === d?.def && k === d.keys.parameters) || (body?.root === at.node && k === d?.keys.exposes);
      if (change.keys.some(role))
        c.at(at.path, change.at, () =>
          within(change.at, () => {
            if (at.node.kind !== d!.def) return defs!.exposes(at.node);
            // the parameters past the bound alone are said at their key, the def's values then not again
            if (defs!.parameters(at.node)) bounded.get(addressKey(change.at))!.said = true;
          }),
        );
      c.at([...at.path, 'params'], change.at, () =>
        within(change.at, () => {
          for (const k of change.keys) {
            if (role(k)) continue;
            const v = at.node.params ? own(at.node.params, k) : undefined;
            const p = spec.params ? own(spec.params, k) : undefined;
            if (v === undefined) {
              if (p?.required) c.report('repr.schema.param.missing', `The param "${k}" is required`, p.doc, k);
            } else if (!p) {
              if (foreignKey(language.id, k) || extensionNode(language.id, spec, at.node)) continue;
              const names = Object.keys(spec.params ?? {});
              const hint = names.slice(0, 20).join(', ') + (names.length > 20 ? ', …' : '');
              c.report('repr.schema.param.unknown', unknownName(k, 'a param it has', names), hint || 'none', k);
            } else {
              c.path.push(k);
              const rows = change.rows?.filter((r) => r.key === k);
              if (rows?.length) writtenRows(c, p, v, rows);
              else c.value(p, v);
              c.path.pop();
            }
          }
        }),
      );
    }
    for (const { at, address, said } of bounded.values())
      if (!said) c.at(at.path, address, () => within(address, () => defs!.values(at.node)));
    for (const { to } of changes.moved) {
      if (inMade(to)) continue;
      const at = locate(root, to);
      const spec = at && own(language.kinds, at.node.kind);
      if (!at || !spec) continue;
      // a use is read as its def root's kind
      c.at(at.path, to, () =>
        within(to, () => {
          const kind = defs?.kindOf(at.node) ?? at.node.kind;
          const s = own(language.kinds, kind);
          if (s) c.parentRule(kind, s, parentOf(at));
        }),
      );
    }
    // the ids the change brought into a child list are unique among their siblings
    const fresh = new Set<string>([...made.map(addressKey), ...changes.moved.map((m) => addressKey(m.to))]);
    for (const p of changes.children) {
      const at = locate(root, p);
      if (!at?.node.children) continue;
      const seen = new Set<string>();
      at.node.children.forEach((child, i) => {
        if (child.id === undefined) return;
        if (!seen.has(child.id)) seen.add(child.id);
        else if (fresh.has(addressKey([...p, child.id])))
          c.at([...at.path, 'children', i], undefined, () =>
            c.report('repr.schema.id.duplicate', 'An earlier sibling has the same id', undefined, 'id'),
          );
      });
    }
  }
}
