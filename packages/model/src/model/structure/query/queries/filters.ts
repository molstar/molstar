/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { SetUtils } from '@molstar/core/util/set';
import { Unit } from '../../structure.js';
import type { QueryContext, QueryFn } from '../context.js';
import { StructureQuery } from '../query.js';
import { StructureSelection } from '../selection.js';
import { structureAreIntersecting } from '../utils/structure-set.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RadiusLookup } from '../utils/structure-distance.js';
import { Structure } from '../../structure/structure.js';
import type { StructureElement } from '../../structure/element.js';
import { SortedArray } from '@molstar/core/data/int';

export function pick(query: StructureQuery, pred: QueryFn<any>): StructureQuery {
  return StructureQuery.ofParts(function* (ctx) {
    const sel = yield* StructureQuery.parts(query, ctx);
    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);
    // the structure is pushed and popped, not an element: a nested pick restores the outer one (perf-audit-2 05/B6)
    ctx.pushCurrentStructure();
    for (const s of StructureSelection.sets(sel)) {
      ctx.currentStructure = s;
      if (pred(ctx)) ret.add(s);
      if (ctx.isDue(100)) yield;
    }
    ctx.popCurrentStructure();
    return ret.getSelection();
  });
}

export function first(query: StructureQuery): StructureQuery {
  return StructureQuery.ofParts(function* (ctx) {
    const sel = yield* StructureQuery.parts(query, ctx);
    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);
    if (sel.kind === 'singletons') {
      if (sel.structure.elementCount > 0) {
        const u = sel.structure.units[0];
        const s = Structure.create([u.getChild(SortedArray.ofSingleton(u.elements[0]))], {
          parent: ctx.inputStructure,
        });
        ret.add(s);
      }
    } else {
      if (sel.structures.length > 0) {
        ret.add(sel.structures[0]);
      }
    }
    return ret.getSelection();
  });
}

export function getCurrentStructureProperties(ctx: QueryContext, props: QueryFn<any>, set: Set<any>) {
  const { units } = ctx.currentStructure;
  const l = ctx.pushCurrentElement();

  l.structure = ctx.currentStructure;
  for (const unit of units) {
    l.unit = unit;
    const elements = unit.elements;

    const fn = props;
    //        if (Unit.isAtomic(unit)) fn = props.atomic;
    //        else fn = props.coarse;
    if (!fn) continue;

    for (let j = 0, _j = elements.length; j < _j; j++) {
      l.element = elements[j];
      set.add(fn(ctx));
    }

    ctx.throwIfTimedOut();
  }
  ctx.popCurrentElement();
  return set;
}

function* getSelectionProperties(ctx: QueryContext, query: StructureQuery, props: QueryFn<any>) {
  const set = new Set();

  const sel = yield* StructureQuery.parts(query, ctx);
  ctx.pushCurrentStructure();
  for (const s of StructureSelection.sets(sel)) {
    ctx.currentStructure = s;
    getCurrentStructureProperties(ctx, props, set);
    if (ctx.isDue(100)) yield;
  }
  ctx.popCurrentStructure();
  return set;
}

export function withSameAtomProperties(
  query: StructureQuery,
  propertySource: StructureQuery,
  props: QueryFn<any>,
): StructureQuery {
  return StructureQuery.ofParts(function* (ctx) {
    const sel = yield* StructureQuery.parts(query, ctx);
    const propSet = yield* getSelectionProperties(ctx, propertySource, props);

    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);
    ctx.pushCurrentStructure();
    for (const s of StructureSelection.sets(sel)) {
      ctx.currentStructure = s;
      const currentProps = getCurrentStructureProperties(ctx, props, new Set());
      if (SetUtils.isSuperset(propSet, currentProps)) {
        ret.add(s);
      }
      if (ctx.isDue(100)) yield;
    }
    ctx.popCurrentStructure();
    return ret.getSelection();
  });
}

export function areIntersectedBy(query: StructureQuery, by: StructureQuery): StructureQuery {
  return StructureQuery.ofParts(function* (ctx) {
    const mask = StructureSelection.unionStructure(yield* StructureQuery.parts(by, ctx));
    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);

    for (const s of StructureSelection.sets(yield* StructureQuery.parts(query, ctx))) {
      if (structureAreIntersecting(mask, s)) ret.add(s);
      if (ctx.isDue(100)) yield;
    }
    return ret.getSelection();
  });
}

export interface WithinParams {
  query: StructureQuery;
  target: StructureQuery;
  minRadius?: number;
  maxRadius: number;
  elementRadius?: QueryFn<number>;
  invert?: boolean;
}

export function within(params: WithinParams): StructureQuery {
  return StructureQuery.ofParts(function* (queryCtx) {
    const ctx: WithinContext = {
      queryCtx,
      selection: yield* StructureQuery.parts(params.query, queryCtx),
      target: yield* StructureQuery.parts(params.target, queryCtx),
      maxRadius: params.maxRadius,
      minRadius: params.minRadius ? Math.max(0, params.minRadius) : 0,
      elementRadius: params.elementRadius ?? noRadius,
      invert: !!params.invert,
    };

    if (ctx.minRadius === 0 && !params.elementRadius) {
      return yield* withinMaxRadiusLookup(ctx);
    }
    return yield* withinRadii(ctx);
  });
}

const noRadius: QueryFn<number> = () => 0;

interface WithinContext {
  queryCtx: QueryContext;
  selection: StructureSelection;
  target: StructureSelection;
  minRadius: number;
  maxRadius: number;
  invert: boolean;
  elementRadius: QueryFn<number>;
}
function* withinMaxRadiusLookup({ queryCtx, selection, target, maxRadius, invert }: WithinContext) {
  const targetLookup = StructureSelection.unionStructure(target).lookup3d;
  const ret = StructureSelection.LinearBuilder(queryCtx.inputStructure);

  const pos = Vec3.zero();
  for (const s of StructureSelection.sets(selection)) {
    const { units } = s;
    let withinRadius = false;
    for (let i = 0, _i = units.length; i < _i; i++) {
      const unit = units[i];
      const { elements, conformation: c } = unit;

      for (let i = 0, _i = elements.length; i < _i; i++) {
        const e = elements[i];
        c.position(e, pos);
        // from center to center: a radius is added only where `elementRadius` asks for it (query.md)
        if (targetLookup.check(pos[0], pos[1], pos[2], maxRadius)) {
          withinRadius = true;
          break;
        }
        if (queryCtx.isDue(20)) yield;
      }
      if (withinRadius) break;
    }
    if (invert) withinRadius = !withinRadius;
    if (withinRadius) ret.add(s);
    if (queryCtx.isDue(100)) yield;
  }

  return ret.getSelection();
}

/** With the atoms' radii, or a least distance: from surface to surface. */
function* withinRadii({ queryCtx, selection, target, minRadius, maxRadius, invert, elementRadius }: WithinContext) {
  const ret = StructureSelection.LinearBuilder(queryCtx.inputStructure);

  queryCtx.pushCurrentElement();
  const lookup = new RadiusLookup(queryCtx, StructureSelection.unionStructure(target), elementRadius);
  for (const s of StructureSelection.sets(selection)) {
    const isIn = minRadius === 0 ? lookup.isWithin(s, maxRadius) : lookup.isBetween(s, minRadius, maxRadius);
    if (isIn !== invert) ret.add(s);
    if (queryCtx.isDue(100)) yield;
  }
  queryCtx.popCurrentElement();

  return ret.getSelection();
}

interface IsConnectedToCtx {
  queryCtx: QueryContext;
  disjunct: boolean;
  input: Structure;
  target: Structure;
}

function checkConnected(ctx: IsConnectedToCtx, structure: Structure) {
  const { queryCtx, input, target, disjunct } = ctx;
  const atomicBond = queryCtx.atomicBond;

  const interBonds = input.interUnitBonds;

  atomicBond.setStructure(input);

  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;

    const inputUnit = input.unitMap.get(unit.id) as Unit.Atomic;

    const {
      offset,
      b,
      edgeProps: { flags, order, key },
    } = inputUnit.bonds;
    const bondedUnits = interBonds.getConnectedUnits(unit.id);
    const buCount = bondedUnits.length;

    const srcElements = unit.elements;
    const inputElements = inputUnit.elements;

    for (let i = 0 as StructureElement.UnitIndex, _i = srcElements.length; i < _i; i++) {
      const inputIndex = SortedArray.indexOf(inputElements, srcElements[i]) as StructureElement.UnitIndex;

      atomicBond.a.unit = inputUnit;
      atomicBond.b.unit = inputUnit;

      // tElement.unit = unit;
      for (let l = offset[inputIndex], _l = offset[inputIndex + 1]; l < _l; l++) {
        // tElement.element = inputElements[b[l]];
        atomicBond.b.element = inputUnit.elements[b[l]];
        if (disjunct && SortedArray.has(unit.elements, atomicBond.b.element)) continue;
        if (!target.hasElement(atomicBond.b)) continue;

        atomicBond.aIndex = inputIndex;
        atomicBond.a.element = srcElements[i];
        atomicBond.bIndex = b[l] as StructureElement.UnitIndex;
        atomicBond.type = flags[l];
        atomicBond.order = order[l];
        atomicBond.key = key[l];
        if (atomicBond.test(queryCtx, true)) return true;
      }

      for (let li = 0; li < buCount; li++) {
        const lu = bondedUnits[li];
        const bUnit = input.unitMap.get(lu.unitB) as Unit.Atomic;
        const bElements = bUnit.elements;
        const bonds = lu.getEdges(inputIndex);
        for (let bi = 0, _bi = bonds.length; bi < _bi; bi++) {
          const bond = bonds[bi];
          atomicBond.b.unit = bUnit;
          atomicBond.b.element = bElements[bond.indexB];
          if (!target.hasElement(atomicBond.b)) continue;
          if (disjunct && structure.hasElement(atomicBond.b)) continue;

          atomicBond.a.unit = inputUnit;
          atomicBond.aIndex = inputIndex;
          atomicBond.a.element = srcElements[i];

          atomicBond.bIndex = bond.indexB;
          atomicBond.type = bond.props.flag;
          atomicBond.order = bond.props.order;
          atomicBond.key = bond.props.key;
          if (atomicBond.test(queryCtx, true)) return true;
        }
      }
    }
  }

  return false;
}

export interface IsConnectedToParams {
  query: StructureQuery;
  target: StructureQuery;
  bondTest?: QueryFn<boolean>;
  disjunct: boolean;
  invert: boolean;
}

export function isConnectedTo({ query, target, disjunct, invert, bondTest }: IsConnectedToParams): StructureQuery {
  return StructureQuery.ofParts(function* (ctx) {
    const targetSel = yield* StructureQuery.parts(target, ctx);
    if (StructureSelection.isEmpty(targetSel)) return targetSel;
    const selection = yield* StructureQuery.parts(query, ctx);
    if (StructureSelection.isEmpty(selection)) return selection;

    const connCtx: IsConnectedToCtx = {
      queryCtx: ctx,
      input: ctx.inputStructure,
      disjunct,
      target: StructureSelection.unionStructure(targetSel),
    };

    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);
    ctx.pushCurrentBond();
    ctx.atomicBond.setTestFn(bondTest);

    for (const s of StructureSelection.sets(selection)) {
      if (checkConnected(connCtx, s)) {
        ret.add(s);
      } else if (invert) {
        ret.add(s);
      }
      if (ctx.isDue(100)) yield;
    }
    ctx.popCurrentBond();

    return ret.getSelection();
  });
}
