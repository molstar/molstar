/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { EffectClass, EffectStage, ScreenEffect } from '../effect.js';
import { EffectList } from '../effect-list.js';
import { orderEffects } from '../effect-order.js';

type Declared = {
  order?: number;
  classes?: EffectClass[];
  after?: EffectClass[];
  before?: EffectClass[];
  underlay?: boolean;
};

function effect(id: string, stage: EffectStage, declared: Declared = {}): ScreenEffect {
  return {
    id,
    param: PD.Boolean(false),
    stage,
    order: declared.order ?? 0,
    classes: declared.classes,
    after: declared.after,
    before: declared.before,
    underlay: declared.underlay,
    reads: [],
    programs: [],
    isEnabled: () => true,
    create: () => ({ plan: () => {}, setSize: () => {}, getByteCount: () => 0, dispose: () => {} }),
  };
}

const ids = (effects: readonly ScreenEffect[]) => effects.map((e) => e.id);

describe('orderEffects', () => {
  it('without constraints: by group, then order, then id', () => {
    const order = orderEffects([
      effect('cas', 'final'),
      effect('b', 'optics', { order: 1 }),
      effect('fringe', 'look'),
      effect('a', 'optics', { order: 1 }),
      effect('first', 'optics'),
      effect('aa', 'antialias'),
    ]);
    expect(ids(order.effects)).toEqual(['first', 'a', 'b', 'fringe', 'aa', 'cas']);
    expect(order.dropped).toEqual([]);
  });

  it('orders by the classes declared before order and id, the rest as without', () => {
    // `blur` at order 0 would run first; after every `focus`, it runs after both, `vignette` before `grain`
    const order = orderEffects([
      effect('blur', 'optics', { classes: ['motion'], after: ['focus'] }),
      effect('dof', 'optics', { order: 5, classes: ['focus'] }),
      effect('bokeh', 'optics', { order: 9, classes: ['focus'] }),
      effect('other', 'optics', { order: 7 }),
      effect('grain', 'look', { classes: ['grain'] }),
      effect('vignette', 'look', { order: 3, before: ['grain'] }),
    ]);
    expect(ids(order.effects)).toEqual(['dof', 'other', 'bokeh', 'blur', 'vignette', 'grain']);
  });

  it('ignores classes no effect has, and constraints across groups', () => {
    const order = orderEffects([
      effect('fringe', 'look', { after: ['focus', 'tone'] }),
      effect('dof', 'optics', { classes: ['focus'], after: ['grade'] }),
      effect('aa', 'antialias', { before: ['focus'] }),
    ]);
    expect(ids(order.effects)).toEqual(['dof', 'fringe', 'aa']);
    expect(order.dropped).toEqual([]);
  });

  it('breaks a cycle by dropping the constraints of the effect listed last, its own only', () => {
    const a = effect('a', 'look', { classes: ['x'], after: ['y'] });
    const b = effect('b', 'look', { order: 1, classes: ['y'], after: ['x'] });
    const c = effect('c', 'look', { order: 2, classes: ['z'], before: ['x'] });
    // listed a, b, c: b's dropped (c's constraint stands: before every `x`)
    const order = orderEffects([a, b, c], [a, b, c]);
    expect(order.dropped).toEqual([b]);
    expect(ids(order.effects)).toEqual(['c', 'b', 'a']);
    // listed b, a, c: a's dropped
    const other = orderEffects([a, b, c], [b, a, c]);
    expect(other.dropped).toEqual([a]);
    expect(ids(other.effects)).toEqual(['c', 'a', 'b']);
  });
});

describe('underlays', () => {
  it('run first, whatever their stage, ordered among themselves as a group', () => {
    const order = orderEffects([
      effect('dof', 'optics', { classes: ['focus'] }),
      effect('sky', 'optics', { underlay: true, order: 2 }),
      effect('cas', 'final'),
      effect('stars', 'final', { underlay: true, order: 1 }),
    ]);
    expect(ids(order.effects)).toEqual(['stars', 'sky', 'dof', 'cas']);
  });

  it('are not constrained by the classes of the other groups', () => {
    const order = orderEffects([
      effect('dof', 'optics', { classes: ['focus'] }),
      effect('sky', 'optics', { underlay: true, after: ['focus'] }),
    ]);
    expect(ids(order.effects)).toEqual(['sky', 'dof']);
    expect(order.dropped).toEqual([]);
  });
});

describe('the user priority', () => {
  it('orders what the constraints leave open, in place of order; never across a constraint or a group', () => {
    const dof = effect('dof', 'optics', { classes: ['focus'] });
    const blur = effect('blur', 'optics', { order: 5, classes: ['motion'], after: ['focus'] });
    const lens = effect('lens', 'optics', { order: 7 });
    const fringe = effect('fringe', 'look');
    const effects = [dof, blur, lens, fringe];
    expect(ids(orderEffects(effects).effects)).toEqual(['dof', 'blur', 'lens', 'fringe']);
    // lens first, blur before dof refused (after every focus), fringe stays in its group
    const order = orderEffects(effects, effects, { lens: -1, blur: -10, fringe: -100 });
    expect(ids(order.effects)).toEqual(['lens', 'dof', 'blur', 'fringe']);
    // the same cycle broken whatever the priority
    const a = effect('a', 'look', { classes: ['x'], after: ['y'] });
    const b = effect('b', 'look', { classes: ['y'], after: ['x'] });
    expect(orderEffects([a, b], [a, b], { b: -5 }).dropped).toEqual([b]);
    expect(orderEffects([a, b], [a, b], { a: -5 }).dropped).toEqual([b]);
  });

  it('drops only the constraints of an effect on the cycle, not of one waiting for it', () => {
    const a = effect('a', 'look', { classes: ['x'], after: ['y'] });
    const b = effect('b', 'look', { classes: ['y'], after: ['x'] });
    // listed last, after the cycle's classes: its constraint kept
    const c = effect('c', 'look', { classes: ['z'], after: ['x'] });
    const order = orderEffects([a, b, c], [a, b, c]);
    expect(order.dropped).toEqual([b]);
    expect(ids(order.effects)).toEqual(['b', 'a', 'c']);
  });

  it("is read by the list's order for a priority, kept while the priority and the list are the same", () => {
    const dof = effect('dof', 'optics', { classes: ['focus'] });
    const lens = effect('lens', 'optics', { order: 7 });
    const list = new EffectList([dof, lens]);
    expect(list.screenFor(undefined)).toBe(list.screen);
    // a priority equal to the effects' own orders: the list's order
    expect(list.screenFor({ dof: 0, lens: 7 })).toBe(list.screen);
    const first = list.screenFor({ lens: -1 });
    expect(ids(first)).toEqual(['lens', 'dof']);
    expect(list.screenFor({ lens: -1 })).toBe(first);
    list.add(effect('cas', 'final'));
    const next = list.screenFor({ lens: -1 });
    expect(next).not.toBe(first);
    expect(ids(next)).toEqual(['lens', 'dof', 'cas']);
  });
});

describe('EffectList order', () => {
  it('sorts with the constraints, telling once of the constraints it drops', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const a = effect('a', 'look', { classes: ['x'], after: ['y'] });
    const b = effect('b', 'look', { order: 1, classes: ['y'], after: ['x'] });
    const list = new EffectList([a]);
    expect(list.droppedConstraints).toEqual([]);
    list.add(b);
    expect(list.droppedConstraints).toEqual([b]);
    expect(ids(list.screen)).toEqual(['b', 'a']);
    expect(warn).toHaveBeenCalledTimes(1);
    expect(warn.mock.calls[0][0]).toContain("'b'");
    list.add(effect('c', 'final'));
    expect(warn).toHaveBeenCalledTimes(1);
    list.remove(b);
    expect(list.droppedConstraints).toEqual([]);
    expect(ids(list.screen)).toEqual(['a', 'c']);
  });
});
