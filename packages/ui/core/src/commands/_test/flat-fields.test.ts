/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { completeArgs } from '../arguments.js';
import type { Fields } from '../fields.js';
import { formFields, formOnlyParams, keptValues, readValue, valueLabel } from '../flat-fields.js';

const params: Fields = {
  label: { kind: 'text', defaultValue: '', label: 'Label' },
  drawing: {
    kind: 'select',
    defaultValue: 'outline',
    options: [
      { value: 'outline', label: 'Outline' },
      { value: 'filled', label: 'Filled' },
    ],
  },
  wholeBeads: { kind: 'boolean', defaultValue: true },
  radius: { kind: 'number', defaultValue: 5, min: 0, max: 20, step: 0.5 },
  count: { kind: 'number', defaultValue: 3 },
  level: {
    kind: 'select',
    defaultValue: 1,
    options: [
      { value: 1, label: 'One' },
      { value: 2, label: 'Two' },
    ],
  },
  color: { kind: 'color', defaultValue: 0xff0000 },
  options: { kind: 'group', fields: { quality: { kind: 'text', defaultValue: 'auto' } } },
  secret: { kind: 'text', defaultValue: 'x', hidden: true },
  note: { kind: 'text', defaultValue: '', label: 'Note', optional: true },
};

describe('formFields', () => {
  const fields = formFields(params, { drawing: { before: 'as' }, label: { format: 'name' } });

  it('reads simple params as inline fields in order, with labels, hints and what is required', () => {
    expect(fields.map((f) => [f.id, f.kind, f.label, f.required])).toEqual([
      ['label', 'text', 'Label', true],
      ['drawing', 'select', 'Drawing', true],
      ['wholeBeads', 'boolean', 'Whole beads', true],
      ['radius', 'slider', 'Radius', true],
      ['count', 'number', 'Count', true],
      ['note', 'text', 'Note', false],
    ]);
    expect(fields[0]?.format).toBe('name');
    expect(fields[1]?.before).toBe('as');
    expect(fields[3]).toMatchObject({ min: 0, max: 20, step: 0.5 });
  });

  it('leaves non-string selects, colors and groups to the full form, and hidden params out of both', () => {
    // A hidden param is offered nowhere ("+ N more options" does not count it); a command's own form may set it.
    expect(formOnlyParams(params, fields)).toEqual(['level', 'color', 'options']);
  });
});

describe('values', () => {
  const fields = formFields(params);
  const field = (id: string) => fields.find((f) => f.id === id)!;

  it('reads values as their fields hold them, or rejects them', () => {
    expect(readValue(field('drawing'), 'filled')).toBe('filled');
    expect(readValue(field('drawing'), 'lines')).toBeUndefined();
    expect(readValue(field('wholeBeads'), 'false')).toBe(false);
    expect(readValue(field('wholeBeads'), true)).toBe(true);
    expect(readValue(field('wholeBeads'), 'maybe')).toBeUndefined();
    expect(readValue(field('radius'), 21)).toBeUndefined();
    expect(readValue(field('radius'), Number.NaN)).toBeUndefined();
    expect(readValue(field('count'), 1e6)).toBe(1e6);
    expect(readValue(field('label'), '')).toBeUndefined();
    expect(readValue(field('note'), '')).toBe('');
  });

  it('keeps only values that fit', () => {
    expect(keptValues(fields, { drawing: 'lines', radius: 2, wholeBeads: 'true', unknown: 'x' })).toEqual({
      radius: 2,
      wholeBeads: true,
    });
  });

  it('shows values by their option label', () => {
    expect(valueLabel(field('drawing'), 'filled')).toBe('Filled');
    expect(valueLabel(field('wholeBeads'), false)).toBe('off');
    expect(valueLabel(field('radius'), 2.5)).toBe('2.5');
  });

  it("gives a run the values over the fields' defaults; optional ones left empty stay absent", () => {
    const args = completeArgs(params, { label: 'Pocket', radius: 2 });
    expect(args).toMatchObject({ label: 'Pocket', radius: 2, drawing: 'outline', wholeBeads: true });
    expect(args.options).toEqual({ quality: 'auto' });
    expect('note' in args).toBe(false);
    expect(completeArgs(params, { note: 'hi' }).note).toBe('hi');
  });
});
