/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The record of a superposition (plugin › Tools › Superposition): the tags of the structure's conformation transform. What
// reads it is apart from what superposes (`run.ts`, a chunk): the panel reads the list after every step.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { StateTransform } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import { TransformStructureConformation } from '@molstar/engine/state/transforms/structure/hierarchy';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import type { SuperposedInfo, SuperposeMethod } from './index.js';

export const SuperpositionTag = 'SuperpositionTransform';
export const Recorded = {
  onto: 'superposed-onto:',
  method: 'superposed-by:',
  rmsd: 'superposed-rmsd:',
  at: 'superposed-at:',
} as const;
/** Whether a tag is of the record. */
export const isRecord = (t: string) => t === SuperpositionTag || Object.values(Recorded).some((p) => t.startsWith(p));
const Methods = new Set<string>(['chains', 'tm-align', 'ligands', 'atoms', 'db']);

type MatrixParams = { transform?: { name: string; params: { data?: Mat4; transpose?: boolean } } };

/** A structure's conformation transform cell, if it has one. */
export function transformCell(engine: PluginContext, structure: Ref) {
  const state = engine.state.data;
  for (const c of state.tree.children.get(structure)?.values() ?? []) {
    const cell = state.cells.get(c);
    if (cell?.transform.transformer === TransformStructureConformation) return cell;
  }
  return undefined;
}

/** Where a structure's conformation transform puts it (the identity without one). */
export function currentMatrix(engine: PluginContext, structure: Ref): Mat4 {
  const t = (transformCell(engine, structure)?.transform.params as MatrixParams | undefined)?.transform;
  if (t?.name !== 'matrix' || !t.params.data) return Mat4.identity();
  const m = Mat4.clone(t.params.data);
  return t.params.transpose ? Mat4.transpose(m, m) : m;
}

/** The structures a superposition moved and that are still where it put them. */
export function superposedNow(ctx: StructFeatureContext): SuperposedInfo[] {
  const { engine } = ctx;
  const within = ctx.config.superposition.sameWithin;
  const loaded = ctx.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
  const out: SuperposedInfo[] = [];
  for (const ref of loaded) {
    const t = transformCell(engine, ref)?.transform;
    if (!t || !StateTransform.hasTag(t, SuperpositionTag) || Mat4.isIdentity(currentMatrix(engine, ref), within))
      continue;
    const tag = (prefix: string) => t.tags?.find((x) => x.startsWith(prefix))?.slice(prefix.length);
    // moved on by hand since: no longer this superposition's (a record without a position is an older session's)
    const at = tag(Recorded.at)?.split(',').map(Number);
    if (at && !Mat4.areEqual(currentMatrix(engine, ref), Mat4.fromArray(Mat4(), at, 0), within)) continue;
    const method = tag(Recorded.method);
    const rmsd = tag(Recorded.rmsd);
    const onto = tag(Recorded.onto);
    out.push({
      structure: ref,
      ...(onto && loaded.includes(onto) ? { reference: onto } : {}),
      ...(method && Methods.has(method) ? { method: method as SuperposeMethod } : {}),
      ...(rmsd !== undefined && rmsd !== 'NaN' ? { rmsd: Number(rmsd) } : {}),
    });
  }
  return out;
}
