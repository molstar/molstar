/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel, paramSections } from '../params-form.js';

const params = {
  type: PD.Select('outline', [
    ['outline', 'Outline'],
    ['surface', 'Surface'],
  ]),
  alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }, PD.Essential),
  probe: PD.Numeric(1.4, { min: 0, max: 3 }, { hideIf: (v: any) => v.type !== 'surface' }),
  hidden: PD.Text('x', { isHidden: true }),
};

describe('ParamsFormModel', () => {
  it('holds values, streams each field only when it changes, and reports changes', () => {
    const changes: string[] = [];
    const form = new ParamsFormModel(params, undefined, { onChange: (_v, name) => changes.push(name) });
    const alphas: number[] = [];
    form.field('alpha').subscribe((a) => alphas.push(a));
    form.set('type', 'surface');
    form.set('alpha', 0.5);
    form.set('alpha', 0.5);
    expect(alphas).toEqual([1, 0.5]);
    expect(changes).toEqual(['type', 'alpha']);
    expect(form.values.value).toMatchObject({ type: 'surface', alpha: 0.5 });
  });

  it('a cancel tells the owner the value before; written elsewhere while held, that is the one before', () => {
    const live: number[] = [];
    const form = new ParamsFormModel(params, undefined, { onChange: (v) => live.push(v.alpha) });
    form.begin('alpha');
    form.set('alpha', 0.5);
    form.cancel('alpha');
    expect([form.values.value.alpha, live]).toEqual([1, [0.5, 1]]);
    // an undo or an agent in mid-press: the owner has 0.3 now
    form.begin('alpha');
    form.set('alpha', 0.6);
    form.load({ ...form.values.value, alpha: 0.3 });
    expect(form.values.value.alpha).toBe(0.6);
    form.set('alpha', 0.7);
    form.cancel('alpha');
    expect([form.values.value.alpha, live.at(-1)]).toEqual([0.3, 0.3]);
  });

  it('written elsewhere after the press’s last value: the release shows that one; before it, the press’s own', () => {
    const live: number[] = [];
    const form = new ParamsFormModel(params, undefined, { onChange: (v) => live.push(v.alpha) });
    form.begin('alpha');
    form.set('alpha', 0.6);
    form.load({ ...form.values.value, alpha: 0.3 });
    form.commit('alpha');
    expect([form.values.value.alpha, live]).toEqual([0.3, [0.6]]);
    form.begin('alpha');
    form.set('alpha', 0.6);
    form.load({ ...form.values.value, alpha: 0.2 });
    form.set('alpha', 0.7);
    form.commit('alpha');
    expect([form.values.value.alpha, live.at(-1)]).toEqual([0.7, 0.7]);
    // its own values read back late are no writes from elsewhere
    form.begin('alpha');
    form.set('alpha', 0.4);
    form.set('alpha', 0.5);
    form.load({ ...form.values.value, alpha: 0.4 });
    form.commit('alpha');
    expect(form.values.value.alpha).toBe(0.5);
  });

  it('follows hideIf on the current values', () => {
    const form = new ParamsFormModel(params);
    const seen: boolean[] = [];
    form.visible('probe').subscribe((v) => seen.push(v));
    form.set('type', 'surface');
    form.set('type', 'outline');
    expect(seen).toEqual([false, true, false]);
  });

  it('sections params as v5: essentials and the rest, uncategorized first, then categories by name; no hidden ones', () => {
    const sections = paramSections({
      a: PD.Numeric(1, {}, { category: 'Shading' }),
      b: PD.Numeric(1, {}, PD.Essential),
      c: PD.Numeric(1, {}, { category: 'Culling' }),
      d: PD.Numeric(1),
      e: PD.Value(1),
      f: PD.Numeric(1, {}, { category: 'Shading' }),
      g: PD.Numeric(1, {}, { isHidden: true }),
    });
    expect(sections).toEqual({
      essentials: [{ names: ['b'] }],
      advanced: [{ names: ['d'] }, { category: 'Culling', names: ['c'] }, { category: 'Shading', names: ['a', 'f'] }],
    });
  });

  it('keeps a fold state per path for the form', () => {
    const form = new ParamsFormModel(params);
    expect(form.fold('/x#open', true).value).toBe(true);
    form.fold('#advanced').set(true);
    expect(form.fold('#advanced').value).toBe(true);
    expect(new ParamsFormModel(params).fold('#advanced').value).toBe(false);
  });

  it('loads authoritative values silently and resets to defaults', () => {
    const changes: string[] = [];
    const form = new ParamsFormModel(params, undefined, { onChange: (_v, name) => changes.push(name) });
    form.load({ ...form.values.value, alpha: 0.2 });
    expect(changes).toEqual([]);
    form.reset();
    expect(form.values.value.alpha).toBe(1);
    expect(changes).toEqual(['alpha']);
  });
});
