/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { KeysModel } from '../keys-model.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';
import { paramField } from '../../forms/param-fields.js';

// A command kept out of the menu by its definition (commands §4.3, Unlisted): its key and its callers as they are.

interface Ctx {
  log: string[];
}

function setup(listed: boolean | undefined, recents: string[] = []) {
  const context = new State<Ctx>({ log: [] });
  const saved: string[][] = [];
  const m = new CommandManager<Ctx>({
    readParam: paramField,
    context: context.asReadonly,
    formats: { get: () => undefined },
    recents: { load: () => recents, save: (ids) => saved.push([...ids]) },
  });
  const cmd = (id: string, more: Partial<CommandDefinition<Ctx>>): CommandDefinition<Ctx> => ({
    id,
    title: `Nudge ${id}`,
    category: 'Move',
    group: 'move',
    run: (_, c) => {
      c.log.push(id);
      return {};
    },
    ...more,
  });
  m.registerGroups([{ id: 'move', title: 'Move' }]);
  m.register([
    cmd('left', { listed, shortcut: { key: 'h' }, priority: () => 1 }),
    cmd('to', {
      listed,
      alias: 'goto',
      params: () => ({ where: PD.Text('') }),
      presets: () => [{ id: 'home', title: 'home', values: { where: 'home' } }],
    }),
    cmd('right', {}),
  ]);
  return { m, context, saved };
}

const ids = (all: readonly { command: CommandDefinition<Ctx> }[]) => all.map((x) => x.command.id);

describe('an unlisted command', () => {
  it('is in no list of the menu: browsing, search, presets, direct, suggested, recent', () => {
    const { m } = setup(false, ['left', 'right']);
    expect(ids(m.children('move').commands)).toEqual(['right']);
    expect(ids(m.query('nudge').matches)).toEqual(['right']);
    expect(m.query('home').matches).toEqual([]);
    expect(m.query('goto home').direct).toBeUndefined();
    const top = m.query('');
    expect([ids(top.suggested), ids(top.recent), ids(top.matches)]).toEqual([[], ['right'], []]);
    // listed as any other without the field
    expect(ids(setup(undefined).m.children('move').commands)).toEqual(['left', 'to', 'right']);
  });

  it('keeps its key, `run`, `open` and its row in the keys help; its runs are no recent ones', async () => {
    const { m, context, saved } = setup(false);
    expect(m.handleKey({ key: 'h' }, false)).toBe(true);
    expect((await m.run('left')).ok).toBe(true);
    expect(m.open('to').kind).toBe('form');
    expect(context.value.log).toEqual(['left', 'left']);
    expect(new KeysModel(m).listed.value.map((c) => c.id)).toEqual(['left']);
    expect([m.recents.value, saved]).toEqual([[], []]);
  });

  it('a group whose commands are all unlisted, at any depth, is not browsed; an empty one is as before', () => {
    const { m } = setup(false);
    m.registerGroups([
      { id: 'hidden', title: 'Hidden' },
      { id: 'inner', title: 'Inner', parent: 'hidden' },
      { id: 'mixed', title: 'Mixed' },
      { id: 'below', title: 'Below', parent: 'mixed' },
      { id: 'empty', title: 'Empty' },
    ]);
    const cmd = (id: string, group: string, listed: boolean) => ({
      id,
      title: id,
      category: 'Move',
      group,
      listed,
      run: () => ({}),
    });
    m.register([
      cmd('a', 'hidden', false),
      cmd('b', 'inner', false),
      cmd('c', 'mixed', false),
      cmd('d', 'below', true),
    ]);
    expect(m.children(undefined).groups.map((g) => g.id)).toEqual(['move', 'mixed', 'empty']);
    expect(m.children('mixed').groups.map((g) => g.id)).toEqual(['below']);
  });
});
