/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { range } from '@molstar/core/util/array';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { GroupManager } from './primitive-groups.js';
import type {
  PrimitiveParams,
  PrimitiveBuilderContext,
  MeshBuilderState,
  LineBuilderState,
} from './primitive-context.js';

function addMeshFaces(
  context: PrimitiveBuilderContext,
  groups: GroupManager,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'mesh'>,
  addFace: (mvsGroup: number, builderGroup: number, a: Vec3, b: Vec3, c: Vec3) => void,
) {
  const a = Vec3.zero();
  const b = Vec3.zero();
  const c = Vec3.zero();

  let { indices, vertices, triangle_groups } = params;
  const nTriangles = Math.floor(indices.length / 3);
  triangle_groups ??= range(nTriangles); // implicit grouping (triangle i = group i)
  const groupSet = groups.allocateMany(node, triangle_groups);

  for (let i = 0; i < nTriangles; i++) {
    const mvsGroup = triangle_groups[i];
    const builderGroup = groupSet.get(mvsGroup)!;
    Vec3.fromArray(a, vertices, 3 * indices[3 * i]);
    Vec3.fromArray(b, vertices, 3 * indices[3 * i + 1]);
    Vec3.fromArray(c, vertices, 3 * indices[3 * i + 2]);

    addFace(mvsGroup, builderGroup, a, b, c);
  }
}

export function addMesh(
  context: PrimitiveBuilderContext,
  { groups, mesh }: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'mesh'>,
) {
  if (!params.show_triangles) return;

  const { group_colors, group_tooltips, color, tooltip } = params;

  addMeshFaces(context, groups, node, params, (mvsGroup, builderGroup, a, b, c) => {
    groups.updateColor(builderGroup, group_colors[mvsGroup] ?? color);
    groups.updateTooltip(builderGroup, group_tooltips[mvsGroup] ?? tooltip);
    mesh.currentGroup = builderGroup;
    MeshBuilder.addTriangle(mesh, a, b, c);
  });
  // this could be slightly improved by only updating color and tooltip once per group instead of once per triangle
}

export function addMeshWireframe(
  context: PrimitiveBuilderContext,
  { groups, lines }: LineBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'mesh'>,
) {
  if (!params.show_wireframe) return;
  const width = params.wireframe_width;

  const { group_colors, group_tooltips, wireframe_color, color, tooltip } = params;

  addMeshFaces(context, groups, node, params, (mvsGroup, builderGroup, a, b, c) => {
    groups.updateColor(builderGroup, wireframe_color ?? group_colors[mvsGroup] ?? color);
    groups.updateTooltip(builderGroup, group_tooltips[mvsGroup] ?? tooltip);
    groups.updateSize(builderGroup, width);
    lines.add(a[0], a[1], a[2], b[0], b[1], b[2], builderGroup);
    lines.add(b[0], b[1], b[2], c[0], c[1], c[2], builderGroup);
    lines.add(c[0], c[1], c[2], a[0], a[1], a[2], builderGroup);
  });
}

export function addLines(
  context: PrimitiveBuilderContext,
  { groups, lines }: LineBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'lines'>,
) {
  const a = Vec3.zero();
  const b = Vec3.zero();

  let { indices, vertices, line_groups, group_colors, group_tooltips, group_widths } = params;
  const width = params.width;

  const nLines = Math.floor(indices.length / 2);
  line_groups ??= range(nLines); // implicit grouping (line i = group i)
  const groupSet = groups.allocateMany(node, line_groups);

  for (let i = 0; i < nLines; i++) {
    const mvsGroup = line_groups[i];
    const builderGroup = groupSet.get(mvsGroup)!;
    groups.updateColor(builderGroup, group_colors[mvsGroup] ?? params.color);
    groups.updateTooltip(builderGroup, group_tooltips[mvsGroup] ?? params.tooltip);
    groups.updateSize(builderGroup, group_widths[mvsGroup] ?? width);

    Vec3.fromArray(a, vertices, 3 * indices[2 * i]);
    Vec3.fromArray(b, vertices, 3 * indices[2 * i + 1]);
    lines.add(a[0], a[1], a[2], b[0], b[1], b[2], builderGroup);
  }
}
