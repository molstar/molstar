/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Applying an override (_spec/patches.md "Patches", Eight ops): a use's `set` applied to its instance (the body root
// with the use's id, a node of its own), `at` and `parent` from the instance's root, an exposed step resolved to its ids
// before the op applies, so an applied op never targets a form. A malformed address is `repr.patch.op`, as validation
// says it; an op whose exposed step names nothing is `repr.patch.target`. The instance is a part of no tree: its refs
// name nodes of the tree it is placed in, so no link integrity runs here (link integrity of a `set` is the tree's
// apply's, through the use).

import type { Language } from '../schema/index.js';
import { type Address, type Node, printAddress } from '../tree/index.js';
import { applyPatch, normalizerOf } from './apply.js';
import { type ExposedLookup, overrideFromNode, patchFromNode } from './language.js';
import { type ApplyOptions, type Op, PatchIssues, type PatchResult } from './patch.js';
import { issueOf } from '../tree/index.js';
import { Work } from './work.js';

export interface OverrideOptions extends Omit<ApplyOptions, 'language' | 'allowDangling' | 'allowRebind'> {
  /** Where an exposed step leads, from the instance's root; absent, an exposed step names nothing. */
  readonly exposed?: ExposedLookup;
}

/**
 * Applies a use's `set` (a node of `<language id>.override`) to an instance, all or nothing, as `applyPatch` applies a
 * patch with the language: what it makes normalized and validated; refs neither followed into the tree nor judged.
 */
export function applyOverride(
  language: Parameters<typeof overrideFromNode>[0],
  instance: Node,
  set: Node,
  options: OverrideOptions = {},
): PatchResult {
  const read = overrideFromNode(language, set, options.exposed);
  if (!read.patch) return { ok: false, issues: read.issues };
  if (read.gone.length)
    return {
      ok: false,
      issues: read.gone.map((i) =>
        issueOf(PatchIssues, 'repr.patch.target', 'The exposed step names no node', {
          path: ['children', i, 'params'],
        }),
      ),
    };
  const r = applyPatch(instance, read.patch, { ...options, language, allowDangling: true, allowRebind: true });
  if (!r.ok) return r;
  const issues = r.issues.filter((i) => i.code !== 'repr.patch.dangling' && i.code !== 'repr.patch.rebound');
  return issues.length === r.issues.length ? r : { ...r, issues };
}

/**
 * The override work's skip mode (_spec/definitions.md "Expansion", A `set` applied): a use's `set` applied op by op to
 * an instance, each op's `at` and `parent` read to ids from the instance's root by the caller (an exposed step
 * resolved), an op the patch work refuses skipped and the rest applied; the values an op sets normalized by the
 * language, the nodes it inserts taken as given (the caller normalizes them before placing their uses: an expanded
 * node may hold shared instances a normalization would walk at every place). No validation, no link integrity, no ref
 * followed: the instance keeps its refs as written.
 */
export class OverrideWork {
  private readonly work: Work;

  constructor(
    language: Language,
    instance: Node,
    languages?: (id: string) => Language | undefined,
    /** A node's height by object (an instance holds shared subtrees): `nodeHeight` walks each at every place. */
    height?: (node: Node) => number,
  ) {
    const normalizer = { ...normalizerOf(language, { languages }), node: (n: Node) => n };
    this.work = new Work(instance, normalizer, height);
  }

  /** One op (a node of the override language), its addresses given as ids: the op applied, or why it is refused. */
  apply(
    op: Node,
    index: number,
    at: Address | undefined,
    parent: Address | undefined,
  ): { readonly op: Op } | { readonly refused: string } {
    const params = { ...(op.params ?? {}) };
    if (at) params.at = printAddress(at);
    if (parent) params.parent = printAddress(parent);
    const read = patchFromNode({ kind: 'patch', children: [{ ...op, params }] });
    if (!read.patch?.ops.length) return { refused: read.issues[0]?.message ?? 'Not an op' };
    const o = read.patch.ops[0];
    const failed = this.work.apply(o, index);
    return failed ? { refused: failed.message } : { op: o };
  }

  /** The instance after the ops applied: untouched subtrees the same objects. */
  finalize(): Node {
    return this.work.finalize();
  }
}
