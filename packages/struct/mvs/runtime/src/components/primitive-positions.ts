/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { type QueryTurns, Structure, StructureElement, StructureSelection } from '@molstar/model/model/structure';
import { StructureQueryHelper } from '@molstar/engine/state/helpers/structure-query';
import { Expression } from '@molstar/struct-query-language/language/expression';
import { substructureFromRows } from '@molstar/model/model/structure/structure/element/schema-selection/row-structure';
import type { MVSAnnotationRow } from '@molstar/mvs/helpers/schemas';
import {
  isComponentExpression,
  isPrimitiveComponentExpression,
  isPrimitiveMolQLExpression,
  isVector3,
  PrimitivePositionT,
} from '@molstar/mvs-builder/tree/mvs/param-types';
import type { PrimitiveBuilderContext } from './primitive-context.js';

/** The places a node's shapes found, for the structures they were found in: moved, they are others. */
const Positions = new WeakMap<
  PrimitiveBuilderContext,
  { structures: Record<string, Structure> } & Pick<PrimitiveBuilderContext, 'positionCache' | 'found'>
>();

export function positionsIn(data: PrimitiveBuilderContext, structures: Record<string, Structure>) {
  const last = Positions.get(data);
  const refs = Object.keys(structures);
  if (
    last &&
    Object.keys(last.structures).length === refs.length &&
    refs.every((r) => last.structures[r] === structures[r])
  )
    return last;
  const now = { structures, positionCache: new Map(), found: new Map<string, StructureSelection | Error>() };
  Positions.set(data, now);
  return now;
}

/** The queries of the positions, asked beforehand in parts: a shape asks each when it is drawn, all in one go. */
export function* findPositions(
  context: PrimitiveBuilderContext,
  turns: QueryTurns | undefined,
): Generator<void, void, void> {
  const { found } = context;
  const asked: Parameters<typeof selectionAt>[1][] = [];
  const visit = (x: unknown) => {
    if (!x || typeof x !== 'object') return;
    if (isPrimitiveMolQLExpression(x as PrimitivePositionT)) asked.push(x as never);
    else for (const v of Object.values(x)) visit(v);
  };
  for (const { params } of context.primitives) visit(params);
  for (const position of asked) {
    const key = JSON.stringify(position);
    // (one that failed is asked again: alone now, it may be run)
    if (!found || (found.has(key) && !(found.get(key) instanceof Error))) continue;
    try {
      const { molql, structure_ref } = position as { molql: Expression; structure_ref?: string };
      const pivot = pivotOf(context, structure_ref);
      found.set(key, (yield* StructureQueryHelper.createAndRunInParts(pivot, molql, turns)).selection);
    } catch (e) {
      // (whoever needs it says why not)
      found.set(key, e instanceof Error ? e : new Error(String(e)));
    }
  }
}

function printEmptySelectionWarning(ctx: PrimitiveBuilderContext, position: PrimitivePositionT): void {
  if (!ctx.emptySelectionWarningPrinted) {
    console.warn(
      'Some primitives use positions which refer to empty substructure, not showing these primitives.',
      position,
      '(There may be more)',
    );
    ctx.emptySelectionWarningPrinted = true;
  }
}

export function addRef(position: PrimitivePositionT, refs: Set<string>) {
  if ((isPrimitiveComponentExpression(position) || isPrimitiveMolQLExpression(position)) && position.structure_ref) {
    refs.add(position.structure_ref);
  }
}

/** Save resolved position into `targetPosition`.
 * Return `true` if the resolved position is defined (i.e. vector or non-empty selection);
 * return `false` if the resolved position is not defined (i.e. empty selection). */
export function resolveBasePosition(
  context: PrimitiveBuilderContext,
  position: PrimitivePositionT,
  targetPosition: Vec3,
): boolean {
  return resolvePosition(context, position, targetPosition, undefined, undefined);
}

const _EmptySphere = Sphere3D.zero();
const _EmptyBox = Box3D.zero();

/** The atoms a position names, in the structure it is of. */
export function selectionAt(
  context: PrimitiveBuilderContext,
  position: Exclude<PrimitivePositionT, readonly number[]>,
): StructureSelection {
  let expr: Expression | undefined;
  let rows: readonly MVSAnnotationRow[] | undefined;
  let pivotRef: string | undefined;

  if (isPrimitiveComponentExpression(position)) {
    rows = position.expressions ?? [position];
    pivotRef = position.structure_ref;
  } else if (isPrimitiveMolQLExpression(position)) {
    expr = position.molql as Expression;
    pivotRef = position.structure_ref;
  } else if (isComponentExpression(position)) {
    rows = [position];
  }

  if (!expr && !rows) {
    console.error('Invalid expression', position);
    throw new Error('Invalid primitive potition expression, see console for details.');
  }

  const pivot = pivotOf(context, pivotRef);
  // (rows are resolved through the model indices, not by running a MolScript query on every atom)
  if (rows) return StructureSelection.Singletons(pivot, substructureFromRows(pivot, rows));
  const found = context.found?.get(JSON.stringify(position));
  if (found instanceof Error) throw found;
  return found ?? StructureQueryHelper.createAndRun(pivot, expr!).selection;
}

function pivotOf(context: PrimitiveBuilderContext, ref: string | undefined): Structure {
  const pivot = !ref ? context.defaultStructure : context.structureRefs[ref];
  if (!pivot) throw new Error(`Structure with ref '${ref ?? '<default>'}' not found.`);
  return pivot;
}

/** Save resolved position into `targetPosition`, `targetSphere`, `targetBox`.
 * Return `true` if the resolved position is defined (i.e. vector or non-empty selection);
 * return `false` if the resolved position is not defined (i.e. empty selection). */
export function resolvePosition(
  context: PrimitiveBuilderContext,
  position: PrimitivePositionT,
  targetPosition: Vec3 | undefined,
  targetSphere: Sphere3D | undefined,
  targetBox: Box3D | undefined,
): boolean {
  if (isVector3(position)) {
    if (targetPosition) Vec3.copy(targetPosition, position as any);
    if (targetSphere) Sphere3D.set(targetSphere, position as any, 0);
    if (targetBox) Box3D.set(targetBox, position as any, position as any);
    return true;
  }

  const cacheKey = JSON.stringify(position);
  if (context.positionCache.has(cacheKey)) {
    const [isDefined, sphere, box] = context.positionCache.get(cacheKey)!;
    if (targetPosition) Vec3.copy(targetPosition, sphere.center);
    if (targetSphere) Sphere3D.copy(targetSphere, sphere);
    if (targetBox) Box3D.copy(targetBox, box);
    return isDefined;
  }

  const selection = selectionAt(context, position);

  let box: Box3D;
  let sphere: Sphere3D;
  let isDefined: boolean;

  if (StructureSelection.isEmpty(selection)) {
    if (targetPosition) Vec3.set(targetPosition, 0, 0, 0);
    box = _EmptyBox;
    sphere = _EmptySphere;
    isDefined = false;
    printEmptySelectionWarning(context, position);
  } else {
    const loci = StructureSelection.toLociWithSourceUnits(selection);
    const boundary = StructureElement.Loci.getBoundary(loci);
    if (targetPosition) Vec3.copy(targetPosition, boundary.sphere.center);
    box = boundary.box;
    sphere = boundary.sphere;
    isDefined = true;
  }

  if (targetSphere) Sphere3D.copy(targetSphere, sphere);
  if (targetBox) Box3D.copy(targetBox, box);

  context.positionCache.set(cacheKey, [isDefined, sphere, box]);
  return isDefined;
}
