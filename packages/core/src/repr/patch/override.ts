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

import type { Node } from '../tree/index.js';
import { applyPatch } from './apply.js';
import { type ExposedLookup, overrideFromNode } from './language.js';
import { type ApplyOptions, PatchIssues, type PatchResult } from './patch.js';
import { issueOf } from '../tree/index.js';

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
