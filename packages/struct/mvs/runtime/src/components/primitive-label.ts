/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import type { PrimitiveParams, PrimitiveBuilderContext, LabelBuilderState } from './primitive-context.js';
import { addRef, resolvePosition } from './primitive-positions.js';

export function resolveLabelRefs(params: PrimitiveParams<'label'>, refs: Set<string>) {
  addRef(params.position, refs);
}

const PrimitiveLabelState = {
  position: Vec3.zero(),
  sphere: Sphere3D.zero(),
};

export function addPrimitiveLabel(
  context: PrimitiveBuilderContext,
  state: LabelBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'label'>,
) {
  const { labels, groups } = state;
  const positionDefined = resolvePosition(
    context,
    params.position,
    PrimitiveLabelState.position,
    PrimitiveLabelState.sphere,
    undefined,
  );
  if (!positionDefined) return;

  const group = groups.allocateSingle(node);
  groups.updateColor(group, params.label_color);
  groups.updateSize(group, params.label_size);

  const offset = PrimitiveLabelState.sphere.radius + params.label_offset;
  labels.add(
    params.text,
    PrimitiveLabelState.position[0],
    PrimitiveLabelState.position[1],
    PrimitiveLabelState.position[2],
    offset,
    1,
    group,
  );
}
