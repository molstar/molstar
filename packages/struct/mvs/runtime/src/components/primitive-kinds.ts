/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { MolstarSubtree } from '@molstar/mvs/tree/molstar/molstar-tree';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { addAngleMesh, addAngleLabel } from './primitive-angle.js';
import { addBoxMesh } from './primitive-box.js';
import type {
  PrimitiveParams,
  PrimitiveBuilderContext,
  MeshBuilderState,
  LabelBuilderState,
  LineBuilderState,
} from './primitive-context.js';
import { addEllipseMesh, addEllipsoidMesh } from './primitive-ellipse.js';
import { resolveLabelRefs, addPrimitiveLabel } from './primitive-label.js';
import { addMesh, addMeshWireframe, addLines } from './primitive-mesh.js';
import { addRef } from './primitive-positions.js';
import { resolveLineRefs, addTubeMesh, addArrowMesh, addDistanceMesh, addDistanceLabel } from './primitive-segments.js';

export function getPrimitiveStructureRefs(primitives: MolstarSubtree<'primitives'>) {
  const refs = new Set<string>();
  for (const c of primitives.children ?? []) {
    if (c.kind !== 'primitive') continue;
    const p = c.params;
    Builders[p.kind].resolveRefs?.(p, refs);
  }
  return refs;
}

interface PrimitiveBuilder {
  builders: {
    mesh?: (context: PrimitiveBuilderContext, state: MeshBuilderState, node: MVSNode<'primitive'>, params: any) => void;
    line?: (context: PrimitiveBuilderContext, state: LineBuilderState, node: MVSNode<'primitive'>, params: any) => void;
    label?: (
      context: PrimitiveBuilderContext,
      state: LabelBuilderState,
      node: MVSNode<'primitive'>,
      params: any,
    ) => void;
  };
  isApplicable?: {
    mesh?: (primitive: any, context: PrimitiveBuilderContext) => boolean;
    line?: (primitive: any, context: PrimitiveBuilderContext) => boolean;
    label?: (primitive: any, context: PrimitiveBuilderContext) => boolean;
  };
  resolveRefs?: (params: any, refs: Set<string>) => void;
}

export const Builders: Record<PrimitiveParams['kind'], PrimitiveBuilder> = {
  mesh: {
    builders: {
      mesh: addMesh,
      line: addMeshWireframe,
    },
    isApplicable: {
      mesh: (m: PrimitiveParams<'mesh'>) => m.show_triangles,
      line: (m: PrimitiveParams<'mesh'>) => m.show_wireframe,
    },
  },
  lines: {
    builders: {
      line: addLines,
    },
  },
  tube: {
    builders: {
      mesh: addTubeMesh,
    },
    resolveRefs: resolveLineRefs,
  },
  arrow: {
    builders: {
      mesh: addArrowMesh,
    },
    resolveRefs: (params: PrimitiveParams<'arrow'>, refs: Set<string>) => {
      addRef(params.start, refs);
      if (params.end) addRef(params.end, refs);
    },
  },
  label: {
    builders: {
      label: addPrimitiveLabel,
    },
    resolveRefs: resolveLabelRefs,
  },
  distance_measurement: {
    builders: {
      mesh: addDistanceMesh,
      label: addDistanceLabel,
    },
    resolveRefs: resolveLineRefs,
  },
  angle_measurement: {
    builders: {
      mesh: addAngleMesh,
      label: addAngleLabel,
    },
    resolveRefs: (params: PrimitiveParams<'angle_measurement'>, refs: Set<string>) => {
      addRef(params.a, refs);
      addRef(params.b, refs);
      addRef(params.c, refs);
    },
  },
  ellipse: {
    builders: {
      mesh: addEllipseMesh,
    },
    resolveRefs: (params: PrimitiveParams<'ellipse'>, refs: Set<string>) => {
      addRef(params.center, refs);
      if (params.major_axis_endpoint) addRef(params.major_axis_endpoint, refs);
      if (params.minor_axis_endpoint) addRef(params.minor_axis_endpoint, refs);
    },
  },
  ellipsoid: {
    builders: {
      mesh: addEllipsoidMesh,
    },
    resolveRefs: (params: PrimitiveParams<'ellipsoid'>, refs: Set<string>) => {
      addRef(params.center, refs);
      if (params.major_axis_endpoint) addRef(params.major_axis_endpoint, refs);
      if (params.minor_axis_endpoint) addRef(params.minor_axis_endpoint, refs);
    },
  },
  box: {
    builders: {
      mesh: addBoxMesh,
    },
    resolveRefs: (params: PrimitiveParams<'box'>, refs: Set<string>) => {
      addRef(params.center, refs);
    },
  },
};

export function hasPrimitiveKind(context: PrimitiveBuilderContext, kind: 'mesh' | 'line' | 'label') {
  for (const c of context.primitives) {
    const params = c.params;
    const b = Builders[params.kind];
    const builderFunction = b.builders[kind];
    if (builderFunction) {
      const test = b.isApplicable?.[kind];
      if (test === undefined || test(params, context)) {
        return true;
      }
    }
  }
  return false;
}

/** A shape a `primitives` node becomes, as `MVSBuildPrimitiveShape`'s `kind` says it. */
export type PrimitiveShapeKind = 'mesh' | 'labels' | 'lines';
const ShapeKinds = { mesh: 'mesh', label: 'labels', line: 'lines' } as const;

export function shapesOf(params: PrimitiveParams): PrimitiveShapeKind[] {
  const { builders, isApplicable } = Builders[params.kind];
  return (['mesh', 'line', 'label'] as const)
    .filter(
      (k) => builders[k] && (isApplicable?.[k] as ((p: PrimitiveParams) => boolean) | undefined)?.(params) !== false,
    )
    .map((k) => ShapeKinds[k]);
}
