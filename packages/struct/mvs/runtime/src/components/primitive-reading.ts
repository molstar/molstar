/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { radToDeg } from '@molstar/core/math/misc';
import { StructureElement, StructureSelection } from '@molstar/model/model/structure';
import { isDefined } from '@molstar/core/util/object';
import type { MolstarNode } from '@molstar/mvs/tree/molstar/molstar-tree';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { isVector3, PrimitivePositionT } from '@molstar/mvs-builder/tree/mvs/param-types';
import type { PrimitiveKind, PrimitiveBuilderContext } from './primitive-context.js';
import { type PrimitiveShapeKind, shapesOf } from './primitive-kinds.js';
import { measured, labelText } from './primitive-measure-text.js';
import { resolveBasePosition, selectionAt } from './primitive-positions.js';

/** Where a primitive is: the atoms it is placed by, a point, or `undefined`: atoms that are not there (it is not drawn). */
export type PrimitivePoint = StructureElement.Loci | Vec3 | undefined;

/** A primitive as a reader's words need it (`_spec/load.md`, Primitives read). */
export interface PrimitiveReading {
  readonly kind: PrimitiveKind | 'dihedral_measurement';
  /** A measurement's, as it is drawn: "2.6 Å", "98°". */
  readonly value?: string;
  /** A label's; a measurement's where another than its value is drawn there (`label_template`). */
  readonly text?: string;
  /** Which shapes of its node draw it: a measurement's line is the mesh's, its text the labels'. */
  readonly shapes: readonly PrimitiveShapeKind[];
  /** A measurement's ends in their order, a line's two, the place of anything else; none of a mesh or lines. */
  readonly points: readonly PrimitivePoint[];
  /** The triangles of a mesh, the lines of lines. */
  readonly count?: number;
}

/** What measures how many points. */
const MeasuredPoints = { distance: 2, angle: 3, dihedral: 4 } as const;
type Measured = keyof typeof MeasuredPoints;

/**
 * What `custom.molstar_measurement` of a `primitives` node says that its children draw together: a measurement
 * MolViewSpec has no primitive for (a dihedral of tubes and a label). A document is anybody's: one that does not read is
 * none.
 */
function measurementOf(node: MolstarNode<'primitives'>) {
  const said = node.custom?.molstar_measurement as { kind?: unknown; points?: unknown } | undefined;
  if (!said || typeof said !== 'object' || !Array.isArray(said.points)) return undefined;
  if (typeof said.kind !== 'string' || !Object.hasOwn(MeasuredPoints, said.kind)) return undefined;
  const kind = said.kind as Measured;
  if (said.points.length !== MeasuredPoints[kind] || !said.points.every((p) => p && typeof p === 'object')) return;
  return { kind, points: said.points as PrimitivePositionT[] };
}

/** The primitives of a node, read: what each is, what it measures and between what. `context`: a shape provider's data. */
export function readPrimitives(context: PrimitiveBuilderContext): PrimitiveReading[] {
  const point = (position: PrimitivePositionT): PrimitivePoint => {
    if (isVector3(position)) return Vec3.fromArray(Vec3(), position as unknown as number[], 0);
    const selection = selectionAt(context, position);
    return StructureSelection.isEmpty(selection) ? undefined : StructureSelection.toLociWithSourceUnits(selection);
  };
  const measure = (
    kind: Measured,
    positions: readonly PrimitivePositionT[],
    node: Pick<MVSNode<'primitive'>, 'custom'>,
    shapes: readonly PrimitiveShapeKind[],
    written?: (value: string) => string,
  ): PrimitiveReading => {
    // (measured as it is drawn: from the same places)
    const at = positions.map((p) => {
      const v = Vec3();
      return resolveBasePosition(context, p, v) ? v : undefined;
    });
    const reading = { kind: `${kind}_measurement` as const, points: positions.map(point), shapes };
    if (!at.every(isDefined)) return reading;
    const [a, b, c, d] = at;
    let value: string;
    if (kind === 'distance') value = `${measured(Vec3.distance(a, b), node)} Å`;
    else {
      const radians =
        kind === 'angle' ? Vec3.angle(Vec3.sub(Vec3(), a, b), Vec3.sub(Vec3(), c, b)) : Vec3.dihedralAngle(a, b, c, d);
      value = `${measured(radToDeg(radians), node)}\u00B0`;
    }
    const text = written?.(value) ?? value;
    return { ...reading, value, ...(text === value ? {} : { text }) };
  };

  const together = measurementOf(context.node);
  if (together) {
    try {
      const shapes = new Set(context.primitives.flatMap((node) => shapesOf(node.params)));
      const label = context.primitives.find((node) => node.params.kind === 'label')?.params;
      const text = label?.kind === 'label' ? label.text : undefined;
      return [measure(together.kind, together.points, context.node, [...shapes], (value) => text ?? value)];
    } catch {
      // (its points are no positions: what is drawn is read)
    }
  }
  return context.primitives.map((node): PrimitiveReading => {
    const p = node.params;
    const shapes = shapesOf(p);
    switch (p.kind) {
      case 'distance_measurement':
        return measure('distance', [p.start, p.end], node, shapes, (v) => labelText(p.label_template, 'distance', v));
      case 'angle_measurement':
        return measure('angle', [p.a, p.b, p.c], node, shapes, (v) => labelText(p.label_template, 'angle', v));
      case 'label':
        return { kind: p.kind, shapes, text: p.text, points: [point(p.position)] };
      case 'tube':
        return { kind: p.kind, shapes, points: [point(p.start), point(p.end)] };
      case 'arrow': {
        const start = point(p.start);
        if (p.end) return { kind: p.kind, shapes, points: [start, point(p.end)] };
        const end = Vec3();
        const isThere = resolveBasePosition(context, p.start, end);
        if (p.direction) Vec3.add(end, end, p.direction as unknown as Vec3);
        return { kind: p.kind, shapes, points: [start, isThere ? end : undefined] };
      }
      case 'mesh':
        return { kind: p.kind, shapes, points: [], count: Math.floor(p.indices.length / 3) };
      case 'lines':
        return { kind: p.kind, shapes, points: [], count: Math.floor(p.indices.length / 2) };
      default:
        return { kind: p.kind, shapes, points: [point(p.center)] };
    }
  });
}
