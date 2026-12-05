/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type EffectStage, EffectStages, type ScreenEffect } from './effect.js';

/** The result of `orderEffects` */
export interface EffectOrder {
  /** in the chain's order */
  readonly effects: readonly ScreenEffect[];
  /** the effects whose constraints were dropped to break a cycle, in the order dropped */
  readonly dropped: readonly ScreenEffect[];
}

/** The groups of the order: the underlays, then the stages */
const UnderlayFirst: readonly (EffectStage | 'underlay')[] = ['underlay', ...EffectStages];

/** The user's priorities by effect id (`PostprocessingProps.priority`): in place of `ScreenEffect.order` where given */
export type EffectPriority = Readonly<Record<string, number>>;

/**
 * The order of `effects` (`listed`: the order they were listed in, for the cycle rule): by group (the underlays,
 * `ScreenEffect.underlay`, then `EffectStages`); within a group by the class constraints (`after`, `before`: a
 * topological sort), what they leave open by the user's `priority` (the effect's `order` where none) and then id (of
 * the effects whose constraints are met, the first by those runs first: without constraints, exactly that order). A cycle (constraints of effects contradicting) drops
 * every constraint the effect listed last among those left declares, then goes on: the priority does not change which
 */
export function orderEffects(
  effects: readonly ScreenEffect[],
  listed: readonly ScreenEffect[] = effects,
  priority?: EffectPriority,
): EffectOrder {
  const result: ScreenEffect[] = [];
  const dropped: ScreenEffect[] = [];
  const listing = new Map(listed.map((e, i) => [e, i]));
  const rank = (e: ScreenEffect) => priority?.[e.id] ?? e.order;
  const compareBase = (a: ScreenEffect, b: ScreenEffect) =>
    rank(a) - rank(b) || (a.id < b.id ? -1 : a.id > b.id ? 1 : 0);
  // the underlays first, whatever their stage (`ScreenEffect.underlay`): every other effect sees the scene over them
  for (const stage of UnderlayFirst) {
    const group = effects
      .filter((e) => (stage === 'underlay' ? !!e.underlay : !e.underlay && e.stage === stage))
      .sort(compareBase);
    if (group.length === 0) continue;
    // the effects whose declared constraints are dropped (a cycle); `a` before `b`: `b` after a class of `a`, or `a`
    // before a class of `b`
    const ignored = new Set<ScreenEffect>();
    const before = (a: ScreenEffect, b: ScreenEffect) =>
      (!ignored.has(b) && b.after && a.classes?.some((c) => b.after!.includes(c))) ||
      (!ignored.has(a) && a.before && b.classes?.some((c) => a.before!.includes(c)));
    const left = [...group];
    while (left.length > 0) {
      // the first, by priority and id, of the effects no other one left must precede
      const next = left.find((b) => !left.some((a) => a !== b && before(a, b)));
      if (next) {
        result.push(next);
        left.splice(left.indexOf(next), 1);
        continue;
      }
      // a cycle: of the effects on one (reaching themselves), those declaring an edge between two of them; the
      // constraints of the one listed last dropped (not those of an effect only waiting for the cycle)
      const reaches = (from: ScreenEffect, to: ScreenEffect) => {
        const seen = new Set<ScreenEffect>();
        const stack = [from];
        while (stack.length > 0) {
          const a = stack.pop()!;
          for (const b of left) {
            if (a === b || seen.has(b) || !before(a, b)) continue;
            if (b === to) return true;
            seen.add(b);
            stack.push(b);
          }
        }
        return false;
      };
      const cyclic = left.filter((e) => reaches(e, e));
      const declares = (e: ScreenEffect) =>
        !ignored.has(e) &&
        cyclic.some(
          (f) =>
            f !== e &&
            ((e.after && f.classes?.some((c) => e.after!.includes(c))) ||
              (e.before && f.classes?.some((c) => e.before!.includes(c)))),
        );
      const last = cyclic.filter(declares).reduce((a, b) => ((listing.get(b) ?? -1) > (listing.get(a) ?? -1) ? b : a));
      ignored.add(last);
      dropped.push(last);
    }
  }
  return { effects: result, dropped };
}
