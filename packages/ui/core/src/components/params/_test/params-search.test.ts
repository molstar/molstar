/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { formSearch, searchParams, shownRows } from '../params-search.js';

// What a view of several forms asks of each (styles §8.4, Long forms, No heading over one row), headless: the rows a
// form shows, its search as a state, and one search over groups whose titles take their words first.

describe('long forms', () => {
  it('`shownRows` counts the rows a form shows; `formSearch` is the form’s search as a state, its scope first', () => {
    const params = {
      a: PD.Boolean(false, { label: 'Alpha' }),
      b: PD.Numeric(1, {}, { label: 'Beta', hideIf: (v: { a: boolean }) => !v.a }),
      c: PD.Text('', { isHidden: true }),
    };
    expect(shownRows(params, { a: false })).toBe(1);
    expect(shownRows(params, { a: true })).toBe(2);
    const form = new ParamsFormModel(params);
    const text = new State('');
    const search = formSearch(form, text, 'Lighting');
    expect(search.value).toBeUndefined();
    text.set('lighting alpha');
    expect(search.value).toMatchObject({ any: true, query: 'alpha' });
    text.set('gamma');
    expect(search.value?.any).toBe(false);
  });

  it('words match across levels: a group’s title and a setting, a setting and its option; every word somewhere', () => {
    const camera = {
      fov: PD.Numeric(45, { min: 10, max: 90 }, { label: 'Field of view' }),
      mode: PD.MappedStatic('perspective', {
        perspective: PD.Group({ depth: PD.Numeric(1) }),
        orthographic: PD.Group({ height: PD.Numeric(1) }),
      }),
    };
    const perf = { quality: PD.Select('auto', [['auto', 'Auto']], { label: 'Quality' }) };
    const groups = [
      { title: 'Camera', params: camera },
      { title: 'Performance', params: perf },
    ];
    const matching = (text: string) =>
      groups.filter((g) => searchParams(g.params, text, { scope: g.title })?.any ?? true).map((g) => g.title);
    expect(matching('camera field')).toEqual(['Camera']);
    expect(matching('mode ortho')).toEqual(['Camera']);
    expect(matching('  QUALITY   perf ')).toEqual(['Performance']);
    expect(matching('perf field')).toEqual([]);
    expect(matching(' ')).toHaveLength(2);
    // a title that takes every word shows its group whole
    expect(searchParams(camera, 'cam', { scope: 'Camera' })).toMatchObject({ any: true, query: '' });
  });

  it('counts no hidden setting: a match only on one a `hideIf` hides is none, until it shows', () => {
    const form = new ParamsFormModel({
      mode: PD.Select('simple', [
        ['simple', 'Simple'],
        ['expert', 'Expert'],
      ]),
      secret: PD.Numeric(1, {}, { isHidden: true, label: 'Secret depth' }),
      tuning: PD.Numeric(1, {}, { label: 'Tuning depth', hideIf: (v: any) => v.mode !== 'expert' }),
    });
    const search = formSearch(form, new State('depth'), 'Advanced');
    expect(search.value?.any).toBe(false);
    form.set('mode', 'expert');
    expect(search.value?.any).toBe(true);
  });
});
