/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { LinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Structure, StructureSelection } from '@molstar/model/model/structure';
import type { MolstarNode } from '@molstar/mvs/tree/molstar/molstar-tree';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { GroupManager } from './primitive-groups.js';

export type PrimitivesParams = MolstarNode<'primitives'>['params'];

type _PrimitiveParams = MolstarNode<'primitive'>['params'];
export type PrimitiveKind = _PrimitiveParams['kind'];
export type PrimitiveParams<T extends PrimitiveKind = PrimitiveKind> = Extract<_PrimitiveParams, { kind: T }>;

export interface MVSPrimitiveShapeSourceData {
  kind: 'mvs-primitives';
  node: MVSNode<'primitives'>;
  groupToNode: Map<number, MVSNode<'primitive'>>;
}

export interface PrimitiveBuilderContext {
  node: MolstarNode<'primitives'>;
  defaultStructure?: Structure;
  structureRefs: Record<string, Structure | undefined>;
  primitives: MolstarNode<'primitive'>[];
  options: PrimitivesParams;
  positionCache: Map<string, [isDefined: boolean, Sphere3D, Box3D]>;
  /** What the queries among the positions found (`findPositions`). */
  found?: Map<string, StructureSelection | Error>;
  instances: Mat4[] | undefined;
  emptySelectionWarningPrinted?: boolean;
}

export interface MeshBuilderState {
  groups: GroupManager;
  mesh: MeshBuilder.State;
}

export interface LabelBuilderState {
  groups: GroupManager;
  labels: TextBuilder;
}

export interface LineBuilderState {
  groups: GroupManager;
  lines: LinesBuilder;
}
