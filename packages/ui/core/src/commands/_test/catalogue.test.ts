/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Everything a program can run, as data (commands §4.9).

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';

interface Ctx {
  item?: string;
}

function setup(commands: CommandDefinition<Ctx>[], ctx: Ctx = { item: 'ref:a' }) {
  const context = new State<Ctx>(ctx);
  const save = vi.fn();
  const preview = { set: vi.fn(), clear: vi.fn() };
  const manager = new CommandManager<Ctx>({
    context: context.asReadonly,
    formats: { get: () => undefined },
    preview,
    recents: { load: () => [], save },
  });
  manager.register(commands);
  return { manager, save, preview };
}

const mark: CommandDefinition<Ctx> = {
  id: 'draw.mark',
  title: 'Mark…',
  description: 'Draws a mark on an item.',
  category: 'Draw',
  fields: { item: { format: 'item' } },
  when: (ctx) => (ctx.item ? true : 'Nothing is picked.'),
  defaults: (ctx) => (ctx.item ? { item: ctx.item } : {}),
  params: () => ({
    item: PD.Text('', { description: 'What to mark.' }),
    lineWidth: PD.Numeric(1, { min: 1, max: 5, step: 1 }),
    note: PD.Optional(PD.Text('')) as PD.Any,
    style: PD.Select('solid', [
      ['solid', 'Solid'],
      ['dash', 'Dashed'],
    ]),
    shadow: PD.Group({ on: PD.Boolean(false) }),
    theme: PD.MappedStatic('flat', {
      flat: PD.Group({ value: PD.Numeric(5) }),
      ramp: PD.Group({ steps: PD.Numeric(3) }),
    }),
    file: PD.File({ accept: '.csv' }),
    data: PD.Value<unknown>(() => {}, { isHidden: true }),
  }),
  run: () => ({}),
};

describe('the catalogue (commands §4.9)', () => {
  it('tells each command and what it takes, as JSON', () => {
    const { manager } = setup([mark, { id: 'draw.clear', title: 'Clear', category: 'Draw', run: () => ({}) }]);
    const all = manager.catalogue();
    expect(JSON.parse(JSON.stringify(all))).toEqual(all);
    expect(all).toEqual([
      {
        id: 'draw.mark',
        title: 'Mark…',
        description: 'Draws a mark on an item.',
        category: 'Draw',
        effect: 'commit',
        asks: true,
        listed: true,
        arguments: [
          { name: 'item', label: 'Item', description: 'What to mark.', kind: 'text', value: 'ref:a', format: 'item' },
          { name: 'lineWidth', label: 'Line width', kind: 'number', value: 1, min: 1, max: 5, step: 1 },
          { name: 'note', label: 'Note', kind: 'text', optional: true },
          {
            name: 'style',
            label: 'Style',
            kind: 'select',
            value: 'solid',
            options: [
              { value: 'solid', label: 'Solid' },
              { value: 'dash', label: 'Dashed' },
            ],
          },
          {
            name: 'shadow',
            label: 'Shadow',
            kind: 'group',
            value: { on: false },
            arguments: [{ name: 'on', label: 'On', kind: 'boolean', value: false }],
          },
          {
            name: 'theme',
            label: 'Theme',
            kind: 'mapped',
            value: { name: 'flat', params: { value: 5 } },
            options: [
              { value: 'flat', label: 'Flat' },
              { value: 'ramp', label: 'Ramp' },
            ],
            variants: {
              flat: [{ name: 'value', label: 'Value', kind: 'number', value: 5 }],
              ramp: [{ name: 'steps', label: 'Steps', kind: 'number', value: 3 }],
            },
          },
          { name: 'file', label: 'File', kind: 'file' },
          { name: 'data', label: 'Data', kind: 'value', hidden: true },
        ],
      },
      {
        id: 'draw.clear',
        title: 'Clear',
        category: 'Draw',
        effect: 'commit',
        asks: false,
        listed: true,
        arguments: [],
      },
    ]);
  });

  it('says why one cannot run and a toggle’s state, in the context asked', () => {
    const { manager } = setup([
      mark,
      { id: 'grid', title: 'Grid', category: 'V', listed: false, on: (c) => !!c.item, run: () => ({}) },
    ]);
    const says = (ctx?: Ctx) => manager.catalogue(ctx).map((c) => [c.reason, c.on, c.listed]);
    expect(says()).toEqual([
      [undefined, undefined, true],
      [undefined, true, false],
    ]);
    expect(says({})).toEqual([
      ['Nothing is picked.', undefined, true],
      [undefined, false, false],
    ]);
  });

  it('one that throws is told with the error; the rest are not lost', () => {
    const no = () => {
      throw new Error('no');
    };
    const { manager } = setup([
      { ...mark, params: no },
      { ...mark, id: 'b', params: undefined, on: no },
    ]);
    expect(manager.catalogue().map((c) => [c.id, c.reason, c.arguments.length, c.on])).toEqual([
      ['draw.mark', 'no', 0, undefined],
      ['b', undefined, 0, undefined],
    ]);
  });

  it('making it changes no state', () => {
    const run = vi.fn(() => ({}));
    const { manager, save, preview } = setup([{ ...mark, run, preview: () => 1, count: async () => '1' }]);
    const told: unknown[] = [];
    manager.outcomes.subscribe((o) => told.push(o));
    const before = [
      manager.commands.value,
      manager.groups.value,
      manager.active.value,
      manager.browsing.value,
      manager.recents.value,
      manager.runs.value,
      manager.keymap.layers.value,
    ];
    manager.catalogue();
    const after = [
      manager.commands.value,
      manager.groups.value,
      manager.active.value,
      manager.browsing.value,
      manager.recents.value,
      manager.runs.value,
      manager.keymap.layers.value,
    ];
    for (let i = 0; i < before.length; i++) expect(after[i]).toBe(before[i]);
    expect(told).toEqual([]);
    for (const f of [run, save, preview.set, preview.clear]) expect(f).not.toHaveBeenCalled();
  });
});
