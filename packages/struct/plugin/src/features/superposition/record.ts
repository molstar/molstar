/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The record of a superposition (plugin › Tools › Superposition): the tags of the structure's own transform. What
// reads it is apart from what superposes (`run.ts`, a chunk): the panel reads the list after every step.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { StateTransform } from '@molstar/core/state';
import { placementOfNode } from '../../engine/decorators.js';
import type { StructFeatureContext } from '../../spec.js';
import type { SuperposedInfo, SuperposeMethod } from './index.js';

export const SuperpositionTag = 'SuperpositionTransform';
export const Recorded = {
  onto: 'superposed-onto:',
  method: 'superposed-by:',
  rmsd: 'superposed-rmsd:',
  /** The pruned fit's: Å, its pairs, all pairs. */
  pruned: 'superposed-pruned:',
  at: 'superposed-at:',
  /** Where the reference was then. */
  from: 'superposed-from:',
} as const;
/** Whether a tag is of the record. */
export const isRecord = (t: string) => t === SuperpositionTag || Object.values(Recorded).some((p) => t.startsWith(p));
const Methods = new Set<string>(['chains', 'tm-align', 'ligands', 'atoms', 'db']);

/**
 * The structures a superposition moved, known by their own transform and its tags; `fits`: whether each still lies on
 * its reference as it put it (either may have been moved since, by hand or by its document; both by the same, it does).
 */
export function superposedNow(ctx: StructFeatureContext): SuperposedInfo[] {
  const { engine } = ctx;
  const within = ctx.config.superposition.sameWithin;
  const loaded = ctx.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
  const out: SuperposedInfo[] = [];
  for (const ref of loaded) {
    // (put back by a reset: no longer moved)
    const { matrix, loaded: from, own } = placementOfNode(engine, ref);
    const t = own.at(-1)?.transform;
    if (!t || !StateTransform.hasTag(t, SuperpositionTag) || Mat4.areEqual(matrix, from, within)) continue;
    const tag = (prefix: string) => t.tags?.find((x) => x.startsWith(prefix))?.slice(prefix.length);
    const read = (prefix: string) => {
      const m = tag(prefix)?.split(',').map(Number);
      return m?.length === 16 ? Mat4.fromArray(Mat4(), m, 0) : undefined;
    };
    const method = tag(Recorded.method);
    const rmsd = tag(Recorded.rmsd);
    // (an older session's record has none)
    const fit = tag(Recorded.pruned)?.split(',').map(Number);
    const pruned = fit?.length === 3 && fit.every(Number.isFinite) ? fit : undefined;
    const onto = tag(Recorded.onto);
    // where it would be now: carried on by what the reference moved since (an older session's record has less of it)
    const at = read(Recorded.at);
    const then = read(Recorded.from);
    if (at && then && onto && loaded.includes(onto)) {
      Mat4.mul(at, Mat4.mul(Mat4(), placementOfNode(engine, onto).matrix, Mat4.invert(Mat4(), then)), at);
    }
    out.push({
      structure: ref,
      fits: !at || Mat4.areEqual(matrix, at, within),
      ...(onto && loaded.includes(onto) ? { reference: onto } : {}),
      ...(method && Methods.has(method) ? { method: method as SuperposeMethod } : {}),
      ...(rmsd !== undefined && rmsd !== 'NaN' ? { rmsd: Number(rmsd) } : {}),
      ...(pruned ? { paired: pruned[2], pruned: { rmsd: pruned[0], paired: pruned[1] } } : {}),
    });
  }
  return out;
}
