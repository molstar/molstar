/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a command takes, as plain fields (commands §2.7).

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { paramField } from '../../forms/param-fields.js';
import { defaultsOf, type Field, type Fields, fieldsOf, isSameValue, type ParamReader } from '../fields.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';
import { checkArgs, mergeArgs } from '../validate.js';

const every: Fields = {
  name: { kind: 'text', defaultValue: 'a' },
  size: { kind: 'number', defaultValue: 2, min: 1, max: 100, scale: 'log', description: 'How large.' },
  mark: { kind: 'boolean', defaultValue: false },
  tint: { kind: 'color', defaultValue: 0xff0000 },
  parts: {
    kind: 'multi-select',
    defaultValue: [1],
    options: [1, 2].map((value) => ({ value, label: `No. ${value}` })),
  },
  range: { kind: 'interval', defaultValue: [0, 1], min: 0, max: 1 },
  box: {
    kind: 'group',
    fields: { on: { kind: 'boolean', defaultValue: true }, w: { kind: 'number', defaultValue: 4 } },
  },
  stops: { kind: 'object-list', defaultValue: [], fields: { at: { kind: 'number', defaultValue: 0 } } },
  look: {
    kind: 'mapped',
    defaultValue: { name: 'flat', params: {} },
    options: ['flat', 'ramp'].map((value) => ({ value, label: value })),
    map: (name): Field =>
      name === 'ramp'
        ? { kind: 'group', fields: { steps: { kind: 'number', defaultValue: 3 } } }
        : { kind: 'group', fields: {} },
  },
  near: {
    kind: 'conditioned',
    defaultValue: 'auto',
    options: ['auto', 'fixed'].map((value) => ({ value, label: value })),
    cases: { auto: { kind: 'text', defaultValue: 'auto' }, fixed: { kind: 'number', defaultValue: 1, min: 0 } },
    caseOf: (v) => (typeof v === 'number' ? 'fixed' : 'auto'),
  },
  when: {
    kind: 'custom',
    type: 'date',
    defaultValue: '2026-01-01',
    check: (v, field) =>
      Number.isNaN(Date.parse(String(v)))
        ? { field, message: `"${field}" takes a date.`, allowed: ['a date'] }
        : undefined,
    describe: () => ({ note: 'A date, as 2026-01-01.' }),
  },
  note: { kind: 'text', defaultValue: '', optional: true },
};

function setup(commands: CommandDefinition<object>[], readParam?: ParamReader) {
  const manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
    preview: { set: () => {}, clear: () => {} },
    ...(readParam ? { readParam } : {}),
  });
  manager.register(commands);
  return manager;
}

const command = (id: string, params: NonNullable<CommandDefinition<object>['params']>, run = vi.fn(() => ({}))) => ({
  def: { id, title: id, category: 'Test', params, run } satisfies CommandDefinition<object>,
  run,
});

describe('plain fields', () => {
  it('their defaults: a group’s are its fields’, an optional one is absent', () => {
    expect(defaultsOf(every)).toMatchObject({ name: 'a', box: { on: true, w: 4 } });
    expect('note' in defaultsOf(every)).toBe(false);
  });

  it('values are checked by them, each kind saying what it takes', () => {
    const wrong = (args: object) => checkArgs(every, args)?.field;
    expect(wrong(defaultsOf(every))).toBeUndefined();
    expect(wrong({ other: 1 })).toBe('other');
    expect(wrong({ size: 0 })).toBe('size');
    expect(wrong({ tint: 'red' })).toBe('tint');
    expect(wrong({ parts: [1, 3] })).toBe('parts');
    expect(wrong({ range: [0, 2] })).toBe('range');
    expect(wrong({ box: { w: 'wide' } })).toBe('box.w');
    expect(wrong({ stops: [{ at: 1 }, { to: 1 }] })).toBe('stops[1].to');
    expect(wrong({ look: { name: 'ramp', params: { steps: 'x' } } })).toBe('look.params.steps');
    expect(wrong({ near: -1 })).toBe('near');
    expect(wrong({ near: 2 })).toBeUndefined();
    expect(checkArgs(every, { when: 'soon' })).toMatchObject({ field: 'when', message: '"when" takes a date.' });
  });

  it('a value given is merged over the defaults, a mapped one over the defaults of its name', () => {
    expect(mergeArgs(every, defaultsOf(every), { box: { w: 9 }, look: { name: 'ramp' } })).toMatchObject({
      box: { on: true, w: 9 },
      look: { name: 'ramp', params: { steps: 3 } },
    });
  });

  it('two values are one when they hold the same, or as the field says', () => {
    expect(isSameValue(every.range, [0, 1], [0, 1])).toBe(true);
    expect(isSameValue(every.range, [0, 1], [0, 0.5])).toBe(false);
    const loose = {
      ...every.name,
      same: (a: string, b: string) => a.toLowerCase() === b.toLowerCase(),
    } as typeof every.name;
    expect(isSameValue(loose, 'A', 'a')).toBe(true);
  });

  it('a command that says them runs, asks and is told as data with no reader', async () => {
    const { def, run } = command('draw', () => every);
    const manager = setup([def]);
    expect((await manager.run('draw', { size: 7 })).ok).toBe(true);
    expect(run.mock.calls[0]).toEqual(expect.arrayContaining([expect.objectContaining({ size: 7, name: 'a' })]));
    expect((await manager.run('draw', { size: 700 })).ok).toBe(false);
    const told = Object.fromEntries(manager.catalogue()[0].arguments.map((a) => [a.name, a]));
    expect(told.size).toMatchObject({ kind: 'number', min: 1, max: 100, value: 2, description: 'How large.' });
    expect(told.when).toMatchObject({ kind: 'date', note: 'A date, as 2026-01-01.' });
    expect(told.look.variants).toMatchObject({ flat: [], ramp: [{ name: 'steps', kind: 'number', value: 3 }] });
    expect(told.note).toMatchObject({ optional: true });
    const opened = manager.open('draw');
    if (opened.kind !== 'form') throw new Error('expected an invocation');
    expect(opened.invocation.state.value.fields.map((f) => [f.id, f.kind])).toEqual([
      ['name', 'text'],
      ['size', 'slider'],
      ['mark', 'boolean'],
      ['note', 'text'],
    ]);
  });
});

describe('definitions of the app’s own', () => {
  it('are read by its reader, beside commands that say fields and within one', async () => {
    const own = command('own', () => ({
      n: PD.Numeric(1, { min: 0, max: 5 }),
      name: { kind: 'text', defaultValue: 'x' },
    }));
    const plain = command('plain', () => ({ n: { kind: 'number', defaultValue: 2 } }));
    const manager = setup([own.def, plain.def], paramField);
    await manager.run('own');
    await manager.run('plain');
    expect(own.run.mock.calls[0]).toEqual(expect.arrayContaining([{ n: 1, name: 'x' }]));
    expect(plain.run.mock.calls[0]).toEqual(expect.arrayContaining([{ n: 2 }]));
  });

  it('without a reader the error names the param and the reader, said once a command however often it is met', async () => {
    const said = vi.spyOn(console, 'error').mockImplementation(() => {});
    const mode = PD.Select('a', [['a', 'A']]);
    const { def } = command('own', () => ({ mode }));
    const other = command('other', () => ({ mode }));
    const manager = setup([
      { ...def, listValues: 'mode' },
      { ...other.def, ask: false, preview: (args) => args },
    ]);
    for (const typed of ['o', 'ow', 'own', 'other']) manager.query(typed);
    expect(said.mock.calls.map((c) => String(c[0]))).toEqual([
      expect.stringMatching(/^Command "own": "mode" is not a field.*`readParam`/),
    ]);
    // a row highlighted: its preview is of the arguments, which cannot be made
    manager.browse('other');
    manager.browse(undefined);
    manager.browse('other');
    expect((await manager.run('other')).ok).toBe(false);
    expect(manager.open('own').kind).toBe('blocked');
    expect(said).toHaveBeenCalledTimes(2);
  });

  it('what checks, merges or fills by fields throws on one that is none, never takes any value', () => {
    const raw = { n: PD.Numeric(1, { min: 0, max: 5 }) } as unknown as Fields;
    expect(() => checkArgs(raw, { n: 'many' })).toThrow(/"n" is not a field.*`readParam`/);
    expect(() => mergeArgs(raw, {}, { n: 1 })).toThrow(/"n" is not a field/);
    expect(() => defaultsOf(raw)).toThrow(/"n" is not a field/);
    expect(() => fieldsOf(raw)).toThrow(/"n" is not a field/);
  });
});
