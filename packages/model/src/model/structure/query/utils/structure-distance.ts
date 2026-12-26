/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Structure, StructureElement, Unit } from '../../structure.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { QueryFn, QueryContext } from '../context.js';
import type { StructureLookup3D } from '../../structure/util/lookup3d.js';

/**
 * Distances to one structure's atoms from surface to surface, each atom with its own radius. The radii are read once an
 * atom and the pairs come from the structure's lookup, out to the largest radius, so a query costs what is near it and
 * not all atoms times all atoms.
 */
export class RadiusLookup {
  private readonly lookup: StructureLookup3D;
  /** By unit id, then the element's index in the unit. */
  private readonly radii = new Map<number, Float64Array>();
  private largest = -Infinity;
  private readonly pivot = Vec3();

  constructor(
    private readonly ctx: QueryContext,
    target: Structure,
    private readonly elementRadius: QueryFn<number>,
  ) {
    this.lookup = target.lookup3d;
    ctx.element.structure = target;
    for (const unit of target.units) {
      const radii = new Float64Array(unit.elements.length);
      ctx.element.unit = unit;
      for (let i = 0, _i = radii.length; i < _i; i++) {
        ctx.element.element = unit.elements[i];
        radii[i] = elementRadius(ctx);
        if (radii[i] > this.largest) this.largest = radii[i];
      }
      this.radii.set(unit.id, radii);
    }
  }

  /** Whether an atom of `s` is at most `maxDist` from one of the target. */
  isWithin(s: Structure, maxDist: number): boolean {
    return this.check(s, (d) => (d <= maxDist ? true : undefined), maxDist) ?? false;
  }

  /** Whether an atom of `s` is closer than `maxDist` to one of the target, and none closer than `minDist`. */
  isBetween(s: Structure, minDist: number, maxDist: number): boolean {
    let within = false;
    const tooNear = this.check(
      s,
      (d) => {
        if (d < minDist) return true;
        if (d < maxDist) within = true;
        return undefined;
      },
      Math.max(minDist, maxDist),
    );
    return within && !tooNear;
  }

  /** `test` over the distances up to `maxDist` (and some over it), until it gives an answer. */
  private check(s: Structure, test: (distance: number) => boolean | undefined, maxDist: number): boolean | undefined {
    const { ctx, pivot } = this;
    for (const unit of s.units) {
      for (let i = 0, _i = unit.elements.length; i < _i; i++) {
        const e = unit.elements[i];
        ctx.element.structure = s;
        ctx.element.unit = unit;
        ctx.element.element = e;
        const radius = this.elementRadius(ctx);
        // a hair more than needed: the test below decides, not the lookup's rounding
        const reach = maxDist + radius + this.largest + 1e-3;
        // no radius, or no target
        if (!(reach > 0)) continue;
        unit.conformation.position(e, pivot);
        const near = this.lookup.find(pivot[0], pivot[1], pivot[2], reach);
        for (let j = 0; j < near.count; j++) {
          const other = this.radii.get(near.units[j].id)![near.indices[j] as StructureElement.UnitIndex];
          const answer = test(Math.max(0, Math.sqrt(near.squaredDistances[j]) - radius - other));
          if (answer !== undefined) return answer;
        }
      }
    }
    return undefined;
  }
}

export function checkStructureMinMaxDistance(
  ctx: QueryContext,
  a: Structure,
  b: Structure,
  minDist: number,
  maxDist: number,
  elementRadius: QueryFn<number>,
) {
  // nothing is within a distance of nothing
  if (a.elementCount === 0 || b.elementCount === 0) return false;

  if (a.elementCount <= b.elementCount) return MinMaxDist.check(ctx, a, b, minDist, maxDist, elementRadius);
  return MinMaxDist.check(ctx, b, a, minDist, maxDist, elementRadius);
}

export function checkStructureMaxRadiusDistance(
  ctx: QueryContext,
  a: Structure,
  b: Structure,
  maxDist: number,
  elementRadius: QueryFn<number>,
) {
  // nothing is within a distance of nothing
  if (a.elementCount === 0 || b.elementCount === 0) return false;

  if (a.elementCount <= b.elementCount) return MaxRadiusDist.check(ctx, a, b, maxDist, elementRadius);
  return MaxRadiusDist.check(ctx, b, a, maxDist, elementRadius);
}

namespace MinMaxDist {
  const enum Result {
    BelowMin,
    WithinMax,
    Miss,
  }

  const distVec = Vec3();
  function inUnit(
    ctx: QueryContext,
    unit: Unit,
    p: Vec3,
    eRadius: number,
    minDist: number,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { elements, conformation: c } = unit,
      dV = distVec;
    ctx.element.unit = unit;
    let withinRange = false;
    for (let i = 0, _i = elements.length; i < _i; i++) {
      const e = elements[i];
      ctx.element.element = e;
      const d = Math.max(0, Vec3.distance(p, c.position(e, dV)) - eRadius - elementRadius(ctx));
      if (d < minDist) return Result.BelowMin;
      if (d < maxDist) withinRange = true;
    }
    return withinRange ? Result.WithinMax : Result.Miss;
  }

  function toPoint(
    ctx: QueryContext,
    s: Structure,
    point: Vec3,
    radius: number,
    minDist: number,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { units } = s;
    ctx.element.structure = s;
    let withinRange = false;
    for (let i = 0, _i = units.length; i < _i; i++) {
      const iu = inUnit(ctx, units[i], point, radius, minDist, maxDist, elementRadius);
      if (iu === Result.BelowMin) return Result.BelowMin;
      if (iu === Result.WithinMax) withinRange = true;
    }
    return withinRange ? Result.WithinMax : Result.Miss;
  }

  const distPivot = Vec3();
  export function check(
    ctx: QueryContext,
    a: Structure,
    b: Structure,
    minDist: number,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { units } = a;
    let withinRange = false;
    for (let i = 0, _i = units.length; i < _i; i++) {
      const unit = units[i];
      const { elements, conformation: c } = unit;
      for (let i = 0, _i = elements.length; i < _i; i++) {
        const e = elements[i];
        // `toPoint` below leaves the other structure's element here
        ctx.element.structure = a;
        ctx.element.unit = unit;
        ctx.element.element = e;
        const tp = toPoint(ctx, b, c.position(e, distPivot), elementRadius(ctx), minDist, maxDist, elementRadius);
        if (tp === Result.BelowMin) return false;
        if (tp === Result.WithinMax) withinRange = true;
      }
    }
    return withinRange;
  }
}

namespace MaxRadiusDist {
  const distVec = Vec3();
  function inUnit(
    ctx: QueryContext,
    unit: Unit,
    p: Vec3,
    eRadius: number,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { elements, conformation: c } = unit,
      dV = distVec;
    ctx.element.unit = unit;
    for (let i = 0, _i = elements.length; i < _i; i++) {
      const e = elements[i];
      ctx.element.element = e;
      if (Math.max(0, Vec3.distance(p, c.position(e, dV)) - eRadius - elementRadius(ctx)) <= maxDist) return true;
    }
    return false;
  }

  function toPoint(
    ctx: QueryContext,
    s: Structure,
    point: Vec3,
    radius: number,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { units } = s;
    ctx.element.structure = s;
    for (let i = 0, _i = units.length; i < _i; i++) {
      if (inUnit(ctx, units[i], point, radius, maxDist, elementRadius)) return true;
    }
    return false;
  }

  const distPivot = Vec3();
  export function check(
    ctx: QueryContext,
    a: Structure,
    b: Structure,
    maxDist: number,
    elementRadius: QueryFn<number>,
  ) {
    const { units } = a;
    for (let i = 0, _i = units.length; i < _i; i++) {
      const unit = units[i];
      const { elements, conformation: c } = unit;
      for (let i = 0, _i = elements.length; i < _i; i++) {
        const e = elements[i];
        // `toPoint` below leaves the other structure's element here
        ctx.element.structure = a;
        ctx.element.unit = unit;
        ctx.element.element = e;
        if (toPoint(ctx, b, c.position(e, distPivot), elementRadius(ctx), maxDist, elementRadius)) return true;
      }
    }
    return false;
  }
}
