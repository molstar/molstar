/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Box, BoxCage } from '@molstar/graphics/geo/primitive/box';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import type { PrimitiveParams, PrimitiveBuilderContext, MeshBuilderState } from './primitive-context.js';
import { resolvePosition } from './primitive-positions.js';

const BoxState = {
  center: Vec3.zero(),
  boundary: Box3D.zero(),
  size: Vec3.zero(),
  cage: BoxCage(),
  translationXform: Mat4.identity(),
  scaleXform: Mat4.identity(),
  xform: Mat4.identity(),
};

export function addBoxMesh(
  context: PrimitiveBuilderContext,
  state: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'box'>,
) {
  if (!params.show_edges && !params.show_faces) return;

  const positionDefined = resolvePosition(context, params.center, BoxState.center, undefined, BoxState.boundary);
  if (!positionDefined) return;
  if (params.extent) {
    Box3D.expand(BoxState.boundary, BoxState.boundary, params.extent as unknown as Vec3);
  }

  if (Box3D.volume(BoxState.boundary) < 1e-3) return;

  const { mesh, groups } = state;

  Mat4.fromScaling(BoxState.scaleXform, Box3D.size(BoxState.size, BoxState.boundary));
  Mat4.fromTranslation(BoxState.translationXform, BoxState.center);
  Mat4.mul(BoxState.xform, BoxState.translationXform, BoxState.scaleXform);

  if (params.show_faces) {
    mesh.currentGroup = groups.allocateSingle(node);
    groups.updateColor(mesh.currentGroup, params.face_color);
    groups.updateTooltip(mesh.currentGroup, params.tooltip);
    MeshBuilder.addPrimitive(mesh, BoxState.xform, Box());
  }

  if (params.show_edges) {
    mesh.currentGroup = groups.allocateSingle(node);
    groups.updateColor(mesh.currentGroup, params.edge_color);
    groups.updateTooltip(mesh.currentGroup, params.tooltip);
    MeshBuilder.addCage(mesh, BoxState.xform, BoxCage(), params.edge_radius, 2, 8);
  }
}
