/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The order of what a search finds (commands §4.3): the fit's tier, its score, then what is known of the command.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';
import { paramField } from '../../forms/param-fields.js';

function found(text: string, commands: (Partial<CommandDefinition<object>> & { title: string })[]) {
  const manager = new CommandManager<object>({
    readParam: paramField,
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  manager.register(commands.map((c, i) => ({ id: `c${i}`, category: 'All', run: () => ({}), ...c })));
  return manager.query(text).matches.map((m) => m.command.title);
}

describe('the order of what is found (commands §4.3)', () => {
  it('tier first: a whole word, a word’s start, letters together; scattered ones not beside them', () => {
    const all = ['Move all parts', 'Remap the colors', 'Mapping', 'Show the density of the map'];
    expect(
      found(
        'map',
        all.map((title) => ({ title })),
      ),
    ).toEqual([...all.slice(1)].reverse());
    // a priority never lifts one over a better fit
    expect(found('map', [{ title: 'Mapping', priority: () => 100 }, { title: 'Load a map' }])).toEqual([
      'Load a map',
      'Mapping',
    ]);
  });

  it('the title itself first; of those that fit alike the order they were registered in, categories together', () => {
    const t = (title: string, category = 'All') => ({ title, category });
    expect(found('surface', [t('Molecular Surface'), t('Coarse Surface'), t('Surface…')])).toEqual([
      'Surface…',
      'Molecular Surface',
      'Coarse Surface',
    ]);
    expect(found('color', [t('Color by chain', 'A'), t('Color it', 'B'), t('Color all', 'A')])).toEqual([
      'Color by chain',
      'Color all',
      'Color it',
    ]);
  });

  it('scattered letters only when nothing fits better', () => {
    const all = [{ title: 'Clear the connection inspections' }, { title: 'Polymer cartoon' }];
    expect(found('cartoon', all)).toEqual(['Polymer cartoon']);
    expect(found('cartoon', all.slice(0, 1))).toEqual(['Clear the connection inspections']);
  });

  it('in a group, scattered letters are left out only for what fits better in it', () => {
    const manager = new CommandManager<object>({
      readParam: paramField,
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
    });
    manager.registerGroups([
      { id: 'a', title: 'A' },
      { id: 'b', title: 'B' },
    ]);
    const c = (id: string, title: string, group: string, more = {}) => ({
      ...{ id, title, group, category: 'All', run: () => ({}) },
      ...more,
    });
    manager.register([
      c('a.map', 'Load a map', 'a', { alias: ['fetch'], params: () => ({ id: PD.Text('') }) }),
      c('b.parts', 'Move all parts', 'b'),
    ]);
    const inside = (text: string, group?: string) => {
      const q = manager.query(text, undefined, group);
      return [q.direct?.command.id, ...q.matches.map((m) => m.command.id)];
    };
    expect(inside('map')).toEqual([undefined, 'a.map']);
    expect(inside('map', 'b')).toEqual([undefined, 'b.parts']);
    expect(inside('fetch x')[0]).toBe('a.map');
    expect(inside('fetch x', 'b')[0]).toBeUndefined();
  });

  it('what was used lately, in a group, is the group’s', async () => {
    const manager = new CommandManager<object>({
      readParam: paramField,
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
    });
    manager.registerGroups([{ id: 'b', title: 'B' }]);
    const c = (id: string, group?: string) => ({ id, title: id, category: 'All', run: () => ({}), group });
    manager.register([c('one'), c('two', 'b')] as CommandDefinition<object>[]);
    for (const id of ['one', 'two']) {
      const r = manager.open(id);
      if (r.kind === 'ran') await r.result;
    }
    const recent = (group?: string) => manager.query('', undefined, group).recent.map((m) => m.command.id);
    expect(recent()).toEqual(['two', 'one']);
    expect(recent('b')).toEqual(['two']);
  });

  it('a long title keeps its place, and is found', () => {
    const long = `Map ${'of every structure loaded here '.repeat(8)}`.trim();
    expect(found('map', [{ title: long }, { title: 'Remap' }])).toEqual([long, 'Remap']);
    expect(found('m', [{ title: `x${'y'.repeat(400)}m` }]).length).toBe(1);
  });

  it('a title before another name that fits alike; another name over a scattered title', () => {
    expect(found('spin', [{ title: 'Turn the camera', alias: 'spin' }, { title: 'Spin' }])).toEqual([
      'Spin',
      'Turn the camera',
    ]);
    expect(found('spin', [{ title: 'Split a line in' }, { title: 'Turn it', alias: 'spin' }])).toEqual(['Turn it']);
  });

  it('priority before the order registered', () => {
    expect(found('download', [{ title: 'Download it' }, { title: 'Download a sample', priority: () => 1 }])).toEqual([
      'Download a sample',
      'Download it',
    ]);
  });
});
