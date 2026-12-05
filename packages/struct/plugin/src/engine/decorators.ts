/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { PluginContext } from '@molstar/plugin/context';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import type { Ref } from '../models/scene-types.js';
import { updateCellParams } from '../models/scene-edit.js';

/**
 * Where what hangs from a structure is: under its last decorator (a conformation transform, inserted the first time it
 * is moved, takes the structure's children under it), else the structure itself. Components, streamed density and
 * whatever else moves with the structure are made and found there.
 */
export function decoratedParent(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  let ref = structure;
  for (;;) {
    const children = state.tree.children.get(ref);
    let next: Ref | undefined;
    if (children) {
      for (const c of children.values()) {
        if (state.cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
      }
    }
    if (!next) return ref;
    ref = next;
  }
}

/**
 * A structure node's conformation transform (v5's: any structure node, a structure or a component): its decorator's
 * matrix updated, or one inserted the first time it is moved (taking the node's children under it, so what hangs from
 * it moves with it); the identity on an unmoved node inserts nothing. Whether anything changed.
 */
export async function setConformation(engine: PluginContext, ref: Ref, matrix: Mat4): Promise<boolean> {
  const state = engine.state.data;
  let existing: Ref | undefined;
  for (const c of state.tree.children.get(ref)?.values() ?? []) {
    if (state.cells.get(c)?.transform.transformer === TransformStructureConformation) existing = c;
  }
  const params = { transform: { name: 'matrix' as const, params: { data: matrix, transpose: false } } };
  if (existing) return updateCellParams(engine, existing, params);
  if (Mat4.areEqual(matrix, Mat4.identity(), 0)) return false;
  await engine
    .build()
    .to(ref)
    .insert(TransformStructureConformation, params as never)
    .commit();
  return true;
}
