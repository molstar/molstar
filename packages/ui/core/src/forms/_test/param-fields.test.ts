/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Core's params read as a command's fields, and fields drawn by a form (params §6).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { defaultOf, defaultsOf, type Fields, isSameValue } from '../../commands/fields.js';
import { checkArgs } from '../../commands/validate.js';
import { formParams } from '../form-params.js';
import { paramField, paramFields } from '../param-fields.js';
import { ParamsFormModel } from '../params-form.js';

const params: PD.Params = {
  text: PD.Text('a', { label: 'Words', description: 'Some.' }),
  many: PD.MultiSelect(
    ['a'],
    [
      ['a', 'A'],
      ['b', 'B'],
    ],
  ),
  one: PD.Select('a', [
    ['a', 'A', 'Letters', 'The first'],
    ['b', 'B'],
  ]),
  size: PD.Numeric(2, { min: 1, max: 9 }, { scale: 'log', isHidden: true }),
  group: PD.Group({ inner: PD.Numeric(3) }, { customDefault: { inner: 7 } }),
  colors: PD.ColorList('blues'),
  note: PD.Optional(PD.Text('')) as PD.Any,
  ref: PD.DataRef() as PD.Any,
};

describe('paramFields', () => {
  it('keeps what a param says, and its defaults', () => {
    const fields = paramFields(params);
    expect(fields.text).toMatchObject({ kind: 'text', defaultValue: 'a', label: 'Words', description: 'Some.' });
    expect(fields.one).toMatchObject({
      options: [
        { value: 'a', label: 'A', group: 'Letters', description: 'The first' },
        { value: 'b', label: 'B' },
      ],
    });
    expect(fields.size).toMatchObject({ kind: 'number', min: 1, max: 9, scale: 'log', hidden: true });
    expect(fields.note).toMatchObject({ optional: true });
    expect(fields.ref).toMatchObject({ kind: 'custom', type: 'data-ref' });
    expect(defaultsOf(fields)).toEqual(PD.getDefaultValues(params));
  });

  it('two values are one as the param has it: a multi-select in any order', () => {
    expect(isSameValue(paramField(params.many), ['a', 'b'], ['b', 'a'])).toBe(true);
    expect(isSameValue(paramField(params.group), { inner: 1 }, { inner: 1 })).toBe(true);
  });

  it('a list of colors is checked color by color', () => {
    const wrong = (colors: unknown) => checkArgs(paramFields(params), { colors })?.field;
    expect(wrong({ kind: 'set', colors: [0xff0000, [0x00ff00, 0.5]] })).toBeUndefined();
    expect(wrong({ kind: 'other', colors: [] })).toBe('colors.kind');
    expect(wrong({ kind: 'set', colors: [0, 'red'] })).toBe('colors.colors[1]');
    expect(wrong([1])).toBe('colors');
    expect(wrong(undefined)).toBeUndefined();
  });

  it('a case of a mapped param is read when it is asked for', () => {
    const map = vi.fn((name: string) => PD.Group({ [name]: PD.Numeric(1) }) as PD.Any);
    const mapped = PD.Mapped(
      'a',
      [
        ['a', 'A'],
        ['b', 'B'],
      ],
      map,
    );
    map.mockClear();
    const field = paramField(mapped);
    expect(map).not.toHaveBeenCalled();
    expect(field.kind === 'mapped' && defaultOf(field.map('b'))).toEqual({ b: 1 });
  });
});

describe('formParams', () => {
  const fields: Fields = {
    name: { kind: 'text', defaultValue: 'a', label: 'Name', optional: true },
    size: { kind: 'number', defaultValue: 2, min: 1, max: 9, scale: 'log' },
    box: { kind: 'group', fields: { w: { kind: 'number', defaultValue: 4 } } },
    look: {
      kind: 'mapped',
      defaultValue: { name: 'ramp', params: { steps: 5 } },
      options: [{ value: 'ramp', label: 'Ramp' }],
      map: () => ({ kind: 'group', fields: { steps: { kind: 'number', defaultValue: 3 } } }),
    },
    near: {
      kind: 'conditioned',
      defaultValue: 'auto',
      options: ['auto', 'fixed'].map((value) => ({ value, label: value })),
      cases: { auto: { kind: 'text', defaultValue: 'auto' }, fixed: { kind: 'number', defaultValue: 1 } },
      caseOf: (v) => (typeof v === 'number' ? 'fixed' : 'auto'),
    },
    at: { kind: 'vec3', defaultValue: [1, 2, 3] },
    own: { kind: 'custom', type: 'mine', defaultValue: 3, like: { kind: 'number', defaultValue: 0, max: 5 } },
  };

  it('draws a field as the param of its kind, which reads back as the field; a param stays itself', () => {
    const drawn = formParams({ ...fields, one: params.one });
    expect(drawn.one).toBe(params.one);
    expect(drawn.name).toMatchObject({ type: 'text', label: 'Name', isOptional: true });
    expect(drawn.own).toMatchObject({ type: 'number', max: 5 });
    const back = paramFields(drawn);
    for (const name of ['name', 'size', 'box', 'look', 'near', 'at'])
      expect({ name, kind: back[name].kind, value: defaultOf(back[name]) }).toEqual({
        name,
        kind: fields[name].kind,
        value: defaultOf(fields[name]),
      });
    expect(back.near.kind === 'conditioned' && back.near.caseOf(4)).toBe('fixed');
  });

  it('a select with no default stays unset, as the run has it', () => {
    const options = ['a', 'b'].map((value) => ({ value, label: value }));
    const drawn = formParams({ unset: { kind: 'select', defaultValue: undefined, optional: true, options } });
    expect(drawn.unset.defaultValue).toBeUndefined();
    // what a form starts with, and what its reset gives
    expect(new ParamsFormModel(drawn).values.value.unset).toBeUndefined();
  });
});
