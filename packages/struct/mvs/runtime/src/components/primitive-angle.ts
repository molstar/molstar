/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  addFixedCountDashedCylinder,
  type BasicCylinderProps,
} from '@molstar/graphics/geo/geometry/mesh/builder/cylinder';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { radToDeg } from '@molstar/core/math/misc';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import type {
  PrimitiveParams,
  PrimitiveBuilderContext,
  MeshBuilderState,
  LabelBuilderState,
} from './primitive-context.js';
import { addEllipseMesh } from './primitive-ellipse.js';
import { measured, labelText } from './primitive-measure-text.js';
import { resolveBasePosition } from './primitive-positions.js';

const AngleState = {
  isDefined: false,
  a: Vec3(),
  b: Vec3(),
  c: Vec3(),
  ba: Vec3(),
  bc: Vec3(),
  labelPos: Vec3(),
  /** Sector radius */
  radius: 0,
  label: '',
};

function syncAngleState(
  context: PrimitiveBuilderContext,
  params: PrimitiveParams<'angle_measurement'>,
  node: MVSNode<'primitive'>,
): void {
  const aDefined = resolveBasePosition(context, params.a, AngleState.a);
  const bDefined = resolveBasePosition(context, params.b, AngleState.b);
  const cDefined = resolveBasePosition(context, params.c, AngleState.c);
  AngleState.isDefined = aDefined && bDefined && cDefined;
  if (!AngleState.isDefined) return;

  Vec3.sub(AngleState.ba, AngleState.a, AngleState.b);
  Vec3.sub(AngleState.bc, AngleState.c, AngleState.b);
  const value = radToDeg(Vec3.angle(AngleState.ba, AngleState.bc));

  const angle = `${measured(value, node)}\u00B0`;
  AngleState.label = labelText(params.label_template, 'angle', angle);

  if (typeof params.section_radius === 'number') {
    AngleState.radius = params.section_radius;
  } else {
    AngleState.radius = Math.min(Vec3.magnitude(AngleState.ba), Vec3.magnitude(AngleState.bc));
    if (typeof params.section_radius_scale === 'number') {
      AngleState.radius *= params.section_radius_scale;
    }
  }
}

export function addAngleMesh(
  context: PrimitiveBuilderContext,
  state: MeshBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'angle_measurement'>,
) {
  syncAngleState(context, params, node);
  if (!AngleState.isDefined) return; // empty substructure in measurement

  const { groups, mesh } = state;

  if (params.show_vector) {
    const radius = params.vector_radius ?? 0.05;
    const cylinderProps: BasicCylinderProps = {
      radiusBottom: radius,
      radiusTop: radius,
      topCap: true,
      bottomCap: true,
    };

    mesh.currentGroup = groups.allocateSingle(node);
    groups.updateColor(mesh.currentGroup, params.vector_color);
    groups.updateTooltip(mesh.currentGroup, AngleState.label);

    let count = Math.ceil(Vec3.magnitude(AngleState.ba) / (2 * radius));
    addFixedCountDashedCylinder(mesh, AngleState.a, AngleState.b, 1.0, count, true, cylinderProps);
    count = Math.ceil(Vec3.magnitude(AngleState.bc) / (2 * radius));
    addFixedCountDashedCylinder(mesh, AngleState.b, AngleState.c, 1.0, count, true, cylinderProps);
  }

  if (params.show_section) {
    const angle = Vec3.angle(AngleState.ba, AngleState.bc);
    Vec3.normalize(AngleState.ba, AngleState.ba);
    Vec3.normalize(AngleState.bc, AngleState.bc);
    Vec3.scale(AngleState.ba, AngleState.ba, AngleState.radius);
    Vec3.scale(AngleState.bc, AngleState.bc, AngleState.radius);

    addEllipseMesh(context, state, node, {
      kind: 'ellipse',
      as_circle: true,
      center: AngleState.b as any,
      major_axis_endpoint: null,
      major_axis: AngleState.ba as any,
      minor_axis_endpoint: null,
      minor_axis: AngleState.bc as any,
      radius_major: AngleState.radius,
      radius_minor: AngleState.radius,
      theta_start: 0,
      theta_end: angle,
      color: params.section_color,
      tooltip: AngleState.label,
    });
  }
}

export function addAngleLabel(
  context: PrimitiveBuilderContext,
  state: LabelBuilderState,
  node: MVSNode<'primitive'>,
  params: PrimitiveParams<'angle_measurement'>,
) {
  const { labels, groups } = state;
  syncAngleState(context, params, node);
  if (!AngleState.isDefined) return; // empty substructure in measurement

  Vec3.normalize(AngleState.ba, AngleState.ba);
  Vec3.normalize(AngleState.bc, AngleState.bc);
  Vec3.scale(AngleState.ba, AngleState.ba, AngleState.radius);
  Vec3.scale(AngleState.bc, AngleState.bc, AngleState.radius);

  let size: number | undefined;
  if (typeof params.label_size === 'number') {
    size = params.label_size;
  } else {
    size = Math.max(AngleState.radius * params.label_auto_size_scale, params.label_auto_size_min);
  }

  Vec3.add(AngleState.labelPos, AngleState.ba, AngleState.bc);
  Vec3.normalize(AngleState.labelPos, AngleState.labelPos);
  Vec3.scale(AngleState.labelPos, AngleState.labelPos, AngleState.radius);
  Vec3.add(AngleState.labelPos, AngleState.labelPos, AngleState.b);

  const group = groups.allocateSingle(node);
  groups.updateColor(group, params.label_color);
  groups.updateSize(group, size);

  labels.add(AngleState.label, AngleState.labelPos[0], AngleState.labelPos[1], AngleState.labelPos[2], 1, 1, group);
}
