/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import * as ShapeUtils from '@molstar/graphics/geo/shape/shape';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { LinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import { Shape } from '@molstar/model/model/shape';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { decodeColor } from '@molstar/mvs/helpers/utils';
import { GroupManager } from './primitive-groups.js';
import type {
  MVSPrimitiveShapeSourceData,
  PrimitiveBuilderContext,
  MeshBuilderState,
  LabelBuilderState,
  LineBuilderState,
} from './primitive-context.js';
import { Builders } from './primitive-kinds.js';

export const BaseLabelProps: PD.Values<Text.Params> = {
  ...PD.getDefaultValues(Text.Params),
  attachment: 'middle-center',
  fontQuality: 3,
  fontWeight: 'normal',
  borderWidth: 0.15,
  borderColor: Color(0x0),
  background: false,
  backgroundOpacity: 0.5,
  tether: false,
};
export const DefaultLabelParams = PD.withDefaults(Text.Params, BaseLabelProps);

export function buildPrimitiveMesh(context: PrimitiveBuilderContext, prev?: Mesh): Shape<Mesh> {
  const meshBuilder = MeshBuilder.createState(1024, 1024, prev);
  const state: MeshBuilderState = { groups: new GroupManager(), mesh: meshBuilder };

  meshBuilder.currentGroup = -1;

  for (const c of context.primitives) {
    const p = c.params;
    const b = Builders[p.kind];
    if (!b) {
      console.warn(`Primitive ${p.kind} not supported`);
      continue;
    }
    b.builders.mesh?.(context, state, c, p);
  }

  const { colors, tooltips } = state.groups;
  const tooltip = context.options?.tooltip ?? '';
  const color = decodeColor(context.options?.color) ?? Color(0);

  return ShapeUtils.create(
    'Mesh',
    {
      kind: 'mvs-primitives',
      node: context.node,
      groupToNode: state.groups.groupToNodeMap,
    } satisfies MVSPrimitiveShapeSourceData,
    MeshBuilder.getMesh(meshBuilder),
    (g) => (colors.get(g) as Color) ?? color,
    (g) => 1,
    (g) => tooltips.get(g) ?? tooltip,
    context.instances,
  );
}

export function buildPrimitiveLines(context: PrimitiveBuilderContext, prev?: Lines): Shape<Lines> {
  const linesBuilder = LinesBuilder.create(1024, 1024, prev);
  const state: LineBuilderState = { groups: new GroupManager(), lines: linesBuilder };

  for (const c of context.primitives) {
    const p = c.params;
    const b = Builders[p.kind];
    if (!b) {
      console.warn(`Primitive ${p.kind} not supported`);
      continue;
    }
    b.builders.line?.(context, state, c, p);
  }

  const { colors, sizes, tooltips } = state.groups;
  const tooltip = context.options?.tooltip ?? '';
  const color = decodeColor(context.options?.color) ?? Color(0);

  return ShapeUtils.create(
    'Lines',
    {
      kind: 'mvs-primitives',
      node: context.node,
      groupToNode: state.groups.groupToNodeMap,
    } satisfies MVSPrimitiveShapeSourceData,
    linesBuilder.getLines(),
    (g) => (colors.get(g) as Color) ?? color,
    (g) => sizes.get(g) ?? 1,
    (g) => tooltips.get(g) ?? tooltip,
    context.instances,
  );
}

export function buildPrimitiveLabels(
  context: PrimitiveBuilderContext,
  prev: Text | undefined,
  props: PD.Values<Text.Params>,
): Shape<Text> {
  const labelsBuilder = TextBuilder.create(
    {
      ...BaseLabelProps,
      ...props,
    },
    1024,
    1024,
    prev,
  );
  const state: LabelBuilderState = { groups: new GroupManager(), labels: labelsBuilder };

  for (const c of context.primitives) {
    const p = c.params;
    const b = Builders[p.kind];
    if (!b) {
      console.warn(`Primitive ${p.kind} not supported`);
      continue;
    }
    b.builders.label?.(context, state, c, p);
  }

  const color = decodeColor(context.options?.label_color) ?? Color(0);
  const { colors, sizes, tooltips } = state.groups;

  return ShapeUtils.create(
    'Labels',
    {
      kind: 'mvs-primitives',
      node: context.node,
      groupToNode: state.groups.groupToNodeMap,
    } satisfies MVSPrimitiveShapeSourceData,
    labelsBuilder.getText(),
    (g) => (colors.get(g) as Color) ?? color,
    (g) => sizes.get(g) ?? 1,
    (g) => tooltips.get(g) ?? '',
    context.instances,
  );
}
