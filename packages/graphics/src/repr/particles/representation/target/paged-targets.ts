/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ParticleTarget, ParticleList } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import {
  createParticleTargetPropsProvider,
  getTargetGeometryChoice,
  type ParticleTargetRepresentationProps,
} from './common.js';

// The targets a page store draws (`paged.ts`): whether a list with templates is its, and whether a list's targets are
// those it drew (its members kept) or map ids it did not.

/** The geometry a slot object's targets are drawn with */
export const SlotsGeometry = 'structure-spheres';

/**
 * Whether a list with templates is drawn by a store's object (`addNested`): every leaf target of it (its own and its
 * templates', in the flattened list's ids) drawn as the store draws (`SlotsGeometry`); else flattened (a target the
 * store does not draw would be left out)
 */
export function isNestedPagedDrawable(
  list: ParticleList,
  props: ParticleTargetRepresentationProps,
  graphics: GraphicsContext | undefined,
) {
  if (!ParticleNesting.hasTemplates(list)) return false;
  const targetProps = createParticleTargetPropsProvider(props);
  for (const target of ParticleNesting.getIdSpace(list).targetMapping.values()) {
    if (getTargetGeometryChoice(target, targetProps(target), graphics) !== SlotsGeometry) return false;
  }
  return true;
}

/** the ids `a` and `b` both map, `b` to another target (`ParticleTarget`) */
export function getChangedTargets(a: ReadonlyMap<number, ParticleTarget>, b: ReadonlyMap<number, ParticleTarget>) {
  const changed: number[] = [];
  if (a === b) return changed;
  for (const [k, v] of b) {
    const before = a.get(k);
    if (before !== undefined && before !== v) changed.push(k);
  }
  return changed;
}

/** Whether `b` maps an id `a` does not: a particle of it skipped where `a` was written (`accepts`), drawn now */
export function hasNewTargets(a: ReadonlyMap<number, ParticleTarget>, b: ReadonlyMap<number, ParticleTarget>) {
  if (a === b) return false;
  for (const k of b.keys()) if (!a.has(k)) return true;
  return false;
}
