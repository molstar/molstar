/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  addFixedCountDashedCylinder,
  addSimpleCylinder,
  type BasicCylinderProps,
} from '@molstar/graphics/geo/geometry/mesh/builder/cylinder';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { PrimitivePositionT } from '@molstar/mvs-builder/tree/mvs/param-types';
import type {
  PrimitiveParams,
  PrimitiveBuilderContext,
  MeshBuilderState,
  LabelBuilderState,
} from './primitive-context.js';
import { measured, labelText } from './primitive-measure-text.js';
import { addRef, resolveBasePosition } from './primitive-positions.js';

export function resolveLineRefs(params: PrimitiveParams<'tube' | 'distance_measurement'>, refs: Set<string>) {
  addRef(params.start, refs);
  addRef(params.end, refs);
}

const lStart = Vec3.zero();
const lEnd = Vec3.zero();

export function addTubeMesh(
  context: PrimitiveBuilderContext,
  { groups, mesh }: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'tube'>,
  options?: { skipResolvePosition?: boolean },
) {
  if (!options?.skipResolvePosition) {
    const startDefined = resolveBasePosition(context, params.start, lStart);
    const endDefined = resolveBasePosition(context, params.end, lEnd);
    if (!startDefined || !endDefined) return;
  }
  const radius = params.radius;

  const cylinderProps: BasicCylinderProps = {
    radiusBottom: radius,
    radiusTop: radius,
    topCap: true,
    bottomCap: true,
  };

  mesh.currentGroup = groups.allocateSingle(node);
  groups.updateColor(mesh.currentGroup, params.color);
  groups.updateTooltip(mesh.currentGroup, params.tooltip);

  if (params.dash_length) {
    const dist = Vec3.distance(lStart, lEnd);
    const count = Math.ceil(dist / (2 * params.dash_length));
    addFixedCountDashedCylinder(mesh, lStart, lEnd, 1.0, count, true, cylinderProps);
  } else {
    addSimpleCylinder(mesh, lStart, lEnd, cylinderProps);
  }
}

const ArrowState = {
  start: Vec3.zero(),
  end: Vec3.zero(),
  dir: Vec3.zero(),
  startCap: Vec3.zero(),
  endCap: Vec3.zero(),
};

export function addArrowMesh(
  context: PrimitiveBuilderContext,
  { groups, mesh }: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'arrow'>,
) {
  const startDefined = resolveBasePosition(context, params.start, ArrowState.start);
  if (!startDefined) return;

  if (params.end) {
    const endDefined = resolveBasePosition(context, params.end, ArrowState.end);
    if (!endDefined) return;
  } else if (params.direction) {
    Vec3.add(ArrowState.end, ArrowState.start, params.direction as any as Vec3);
  } else {
    console.warn(`Primitive arrow does not contain "end" nor "distance". Not showing.`);
    return;
  }

  Vec3.sub(ArrowState.dir, ArrowState.end, ArrowState.start);
  Vec3.normalize(ArrowState.dir, ArrowState.dir);

  if (params.length) {
    Vec3.scaleAndAdd(ArrowState.end, ArrowState.start, ArrowState.dir, params.length);
  }

  const length = Vec3.distance(ArrowState.start, ArrowState.end);
  if (length < 1e-3) return;

  const tubeRadius = params.tube_radius;
  const tubeProps: BasicCylinderProps = {
    radiusBottom: tubeRadius,
    radiusTop: tubeRadius,
    topCap: !params.show_end_cap,
    bottomCap: !params.show_start_cap,
  };

  mesh.currentGroup = groups.allocateSingle(node);
  groups.updateColor(mesh.currentGroup, params.color);
  groups.updateTooltip(mesh.currentGroup, params.tooltip);

  if (params.show_start_cap) {
    const startRadius = params.start_cap_radius ?? 2 * tubeRadius;
    const startCapLength = params.start_cap_length ?? 2 * startRadius;
    Vec3.scaleAndAdd(ArrowState.startCap, ArrowState.start, ArrowState.dir, startCapLength);
    addSimpleCylinder(mesh, ArrowState.startCap, ArrowState.start, {
      radiusBottom: startRadius,
      radiusTop: 0,
      topCap: false,
      bottomCap: true,
      radialSegments: 12,
    });
  } else {
    Vec3.copy(ArrowState.startCap, ArrowState.start);
  }

  if (params.show_end_cap) {
    const endRadius = params.end_cap_radius ?? 2 * tubeRadius;
    const endCapLength = params.end_cap_length ?? 2 * endRadius;
    Vec3.scaleAndAdd(ArrowState.endCap, ArrowState.end, ArrowState.dir, -endCapLength);
    addSimpleCylinder(mesh, ArrowState.endCap, ArrowState.end, {
      radiusBottom: endRadius,
      radiusTop: 0,
      topCap: false,
      bottomCap: true,
      radialSegments: 12,
    });
  } else {
    Vec3.copy(ArrowState.endCap, ArrowState.end);
  }

  if (params.show_tube) {
    if (params.tube_dash_length) {
      const dist = Vec3.distance(ArrowState.startCap, ArrowState.endCap);
      const count = Math.ceil(dist / (2 * params.tube_dash_length));
      addFixedCountDashedCylinder(mesh, ArrowState.startCap, ArrowState.endCap, 1.0, count, true, tubeProps);
    } else {
      addSimpleCylinder(mesh, ArrowState.startCap, ArrowState.endCap, tubeProps);
    }
  }
}

/** Return distance in angstroms, or `undefined` if any of the endpoints corresponds to empty substructure.
 * This function also sets `lStart`, `lEnd` globals. */
function computeDistance(
  context: PrimitiveBuilderContext,
  start: PrimitivePositionT,
  end: PrimitivePositionT,
): number | undefined {
  const startDefined = resolveBasePosition(context, start, lStart);
  const endDefined = resolveBasePosition(context, end, lEnd);
  if (startDefined && endDefined) return Vec3.distance(lStart, lEnd);
  else return undefined;
}

// /** Return text for distance measurement label/tooltip. */
function distanceLabel(
  distance: number,
  params: PrimitiveParams<'distance_measurement'>,
  node: MVSNode<'primitive'>,
): string {
  const distStr = `${measured(distance, node)} Å`;
  return labelText(params.label_template, 'distance', distStr);
}

export function addDistanceMesh(
  context: PrimitiveBuilderContext,
  state: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'distance_measurement'>,
) {
  const distance = computeDistance(context, params.start, params.end); // sets lStart, lEnd
  if (distance === undefined) return; // empty substructure in measurement
  const tooltip = distanceLabel(distance, params, node);
  addTubeMesh(context, state, node, { ...params, tooltip } as any, { skipResolvePosition: true });
}

const labelPos = Vec3.zero();

export function addDistanceLabel(
  context: PrimitiveBuilderContext,
  state: LabelBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'distance_measurement'>,
) {
  const { labels, groups } = state;
  const dist = computeDistance(context, params.start, params.end); // sets lStart, lEnd
  if (dist === undefined) return; // empty substructure in measurement

  let size: number | undefined;
  if (typeof params.label_size === 'number') {
    size = params.label_size;
  } else {
    size = Math.max(dist * params.label_auto_size_scale, params.label_auto_size_min);
  }

  Vec3.add(labelPos, lStart, lEnd);
  Vec3.scale(labelPos, labelPos, 0.5);

  const group = groups.allocateSingle(node);
  groups.updateColor(group, params.label_color);
  groups.updateSize(group, size);

  labels.add(distanceLabel(dist, params, node), labelPos[0], labelPos[1], labelPos[2], 1.05 * params.radius, 1, group);
}
