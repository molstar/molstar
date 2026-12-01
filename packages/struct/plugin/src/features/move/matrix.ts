/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A model's matrix as its transform decorator holds it (plugin › Tools › Move): read at start (the handles' model), the
// rest of the move area in its lazy chunk (`area-run.ts`).

import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { PluginContext } from '@molstar/plugin/context';
import { TransformParticleList } from '@molstar/plugin/state/transforms/particles/transform';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import { VolumeTransform } from '@molstar/plugin/state/transforms/volume/ops';
import { decoratorOf } from '../../models/scene-cells.js';
import type { Ref } from '../../models/scene-types.js';
import { shapeMatrix } from '../shape/index.js';
import type { MoveKind } from './area.js';

const decoratorMatrix = (engine: PluginContext, ref: Ref, transformer: string): Mat4 => {
  const d = decoratorOf(engine, ref, transformer);
  const t = d
    ? (engine.state.data.cells.get(d)?.transform.params as { transform?: MatrixParams } | undefined)?.transform
    : undefined;
  return t?.name === 'matrix' ? matrixOf(t) : Mat4.identity();
};

interface MatrixParams {
  name: string;
  params: { data: Mat4; transpose: boolean };
}
const matrixOf = (t: MatrixParams) => {
  const m = Mat4.clone(t.params.data);
  return t.params.transpose ? Mat4.transpose(m, m) : m;
};

/** A structure's conformation transform (identity when it is not moved). */
export function structureMatrix(engine: PluginContext, ref: Ref): Mat4 {
  const state = engine.state.data;
  for (const c of state.tree.children.get(ref)?.values() ?? []) {
    const cell = state.cells.get(c);
    if (cell?.transform.transformer !== TransformStructureConformation) continue;
    const t = (cell.transform.params as { transform?: MatrixParams }).transform;
    if (t?.name === 'matrix') return matrixOf(t);
  }
  return Mat4.identity();
}

/** A model's matrix now (identity when not moved). */
export function matrixNow(engine: PluginContext, kind: MoveKind, ref: Ref): Mat4 {
  switch (kind) {
    case 'structure':
    case 'component':
      return structureMatrix(engine, ref);
    case 'shape':
      return shapeMatrix(engine, ref);
    case 'volume':
      return decoratorMatrix(engine, ref, `ms-plugin.${VolumeTransform.definition.name}`);
    case 'particles':
      return decoratorMatrix(engine, ref, `ms-plugin.${TransformParticleList.definition.name}`);
  }
}
