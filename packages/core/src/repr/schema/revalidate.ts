/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Re-validation of uses (_spec/patches.md "Patches", Link integrity, re-validation): an apply that changes a def
// passes its uses, transitively, here; each is checked whole as validation checks a use (its arguments by the def's
// parameters, its `set` on the surface, its parent rule by its def root's kind), and a def whose parameters changed has
// its body's holes checked again. Only what the edit made wrong refuses it: each is checked in the old root too, and an
// issue it had there is not said again. The cost is the uses and those bodies, never the tree.

import type { Address } from '../tree/address.js';
import type { Issue, Node, TreePath } from '../tree/index.js';
import { own } from '../tree/index.js';
import { checker, type ValidateOptions } from './checker.js';
import type { Language } from './language.js';
import { heldUses } from './definitions.js';
import { locate } from './validate-changes.js';
import { bodyAt } from './validate-defs.js';

type Check = ReturnType<typeof checker>;

/** A root's checker, shared by every node checked in it: the defs' skeletons are built once a root (D1, once a def). */
function checkerOf(language: Language, root: Node, options: ValidateOptions): Check {
  const c = checker(language, options);
  c.setTree(root);
  return c;
}

/** A node at `address` checked as a host of uses (a use whole, or the slots holding them), or a def whole. */
function check(
  c: Check,
  language: Language,
  root: Node,
  address: Address,
  what: 'uses' | 'def',
): { issues: Issue[]; path: TreePath } | undefined {
  const d = language.definitions!;
  const at = locate(root, address);
  if (!at) return undefined;
  const defs = c.defs(language)!;
  const start = c.issues.length;
  const parent =
    at.parent && at.parent.kind !== d.def && own(language.kinds, at.parent.kind) ? at.parent.kind : undefined;
  c.run(() =>
    c.at(at.path, [...address], () =>
      c.inBody(bodyAt(language, root, address), () => {
        if (what === 'def') return defs.def(at.node);
        const spec = own(language.kinds, at.node.kind);
        if (at.node.kind === d.use) {
          if (spec) defs.use(at.node, parent, spec);
          return;
        }
        for (const h of heldUses(d, at.node)) {
          const key = h.rel[1] as string;
          const p = spec?.params ? own(spec.params, key) : undefined;
          if (!p) continue;
          c.path.push('params', key);
          c.value(p, at.node.params![key]);
          c.path.length -= 2;
        }
      }),
    ),
  );
  // each node's issues its own: the checker's count (its bound) starts again
  return { issues: c.issues.splice(start), path: at.path };
}

/** An issue's place below the node checked, and what it says: how one is found again in the other root. */
const keyOf = (i: Issue, base: TreePath) =>
  `${i.code}\u0000${i.message}\u0000${(i.path ?? []).slice(base.length).join('/')}`;

/**
 * What an edit of defs made wrong in the uses it reaches (`uses`, by their address now and in the old root) and in
 * the bodies of the defs whose parameters it changed (`defs`, now and then): each checked in both roots, the new
 * root's issues the old root's did not have.
 */
export function revalidateUses(
  language: Language,
  before: Node,
  after: Node,
  uses: readonly { readonly now: Address; readonly was?: Address }[],
  defs: readonly { readonly now: Address; readonly was?: Address }[],
  options: ValidateOptions = {},
): Issue[] {
  if (!language.definitions) return [];
  const out: Issue[] = [];
  let cNow: Check | undefined;
  let cThen: Check | undefined;
  const each = (items: typeof uses, what: 'uses' | 'def') => {
    for (const u of items) {
      const now = check((cNow ??= checkerOf(language, after, options)), language, after, u.now, what);
      if (!now?.issues.length) continue;
      const then = u.was
        ? check((cThen ??= checkerOf(language, before, options)), language, before, u.was, what)
        : undefined;
      const had = new Set(then?.issues.map((i) => keyOf(i, then.path)));
      for (const i of now.issues) if (!had.has(keyOf(i, now.path))) out.push(i);
    }
  };
  each(uses, 'uses');
  each(defs, 'def');
  return out;
}
