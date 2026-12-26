/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandFormat, CommandMenuPrefix } from '@molstar/ui/commands/types';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { createStructMenu, type StructMenu } from '../menu.js';
import { TargetFormat } from '../menu-formats.js';
import { MenuGroups } from '../menu-groups.js';
import type { StructCommand, StructCommandContext } from '../types.js';

// The command menu's model (plugin › Commands › Menu): the formats port, the groups from `groupMin`, the prefixes and
// the forms by id. One plugin for the file.

const command = (id: string, group?: string, extra: Partial<StructCommand> = {}): StructCommand => ({
  id,
  title: id,
  category: 'Test',
  effect: 'read',
  ...(group ? { group } : {}),
  run: async (args) => ({ data: args }),
  ...extra,
});

const color: CommandFormat<StructCommandContext> = {
  check: (text) => (/^#[0-9a-f]{6}$/i.test(text) ? { ok: true, value: text } : { ok: false, message: 'Not a color' }),
  complete: () => [{ value: '#ff0000', label: 'red' }],
};

const prefix = (char: string, title: string): CommandMenuPrefix => ({ char, title, items: () => [] });

const Menus: StructFeature = {
  id: 'menu-test',
  title: 'Menu test',
  commands: () => [
    command('menu-test.pick', undefined, {
      params: () => ({ target: PD.Text(''), color: PD.Text('#000000') }),
      fields: { target: { format: 'target' }, color: { format: 'color' } },
    }),
    command('menu-test.a', 'menu-test.big'),
    command('menu-test.b', 'menu-test.big'),
    command('menu-test.c', 'menu-test.inner'),
    command('menu-test.d', 'menu-test.small'),
    command('menu-test.e', 'menu-test.small'),
    // a key's command, never in the menu: no third of its group
    command('menu-test.f', 'menu-test.small', { listed: false }),
  ],
  groups: [
    { id: 'menu-test.big', title: 'Big' },
    // a subgroup's commands count for its parent too
    { id: 'menu-test.inner', title: 'Inner', parent: 'menu-test.big' },
    { id: 'menu-test.small', title: 'Small' },
    {
      id: 'menu-test.mode',
      title: 'Mode',
      shared: { name: 'mode', title: 'Mode', options: [['a', 'A']], default: 'a' },
    },
  ],
  menu: {
    formats: { color },
    prefixes: () => [prefix('@', 'Nodes')],
    rowsOf: (text) => (text === 'something' ? [{ id: 'first', label: 'First', run: () => {} }] : []),
  },
};

const Second: StructFeature = {
  id: 'menu-second',
  title: 'Second',
  menu: {
    prefixes: () => [prefix('@', 'Other nodes'), prefix('#', 'Snapshots')],
    rowsOf: (text) => (text === 'something' ? [{ id: 'second', label: 'Second', run: () => {} }] : []),
  },
};

const Throwing: StructFeature = {
  id: 'menu-throwing',
  title: 'Throwing',
  menu: {
    prefixes: () => {
      throw new Error('no list');
    },
    rowsOf: () => {
      throw new Error('no rows');
    },
  },
};

let plugin: StructPluginInternals;
// the file's menu model (the formats and the shown groups are a menu model's, installed by the first)
let menu: StructMenu;
beforeAll(async () => {
  plugin = (await testStructPlugin({ features: [Menus, Second, Throwing] })) as StructPluginInternals;
  menu = createStructMenu(plugin);
});
afterAll(() => plugin.dispose());

const ctx = () => plugin.commands.context.value;
// a read through the manager makes the lazy groups (`@molstar/ui` commands §4.2), as the menu's browsing does
// this file's groups (the composition's own, the look's Preset and Styles, are tested where they are declared)
const mine = (ids: readonly { id: string }[]) => ids.map((g) => g.id).filter((id) => id.startsWith('menu-test.'));
const groupIds = () => {
  plugin.commands.children(undefined);
  return mine(plugin.commands.groups.value);
};
/** The sources of the issues `which` keeps (the issues of creation's open: a repeated one listed once). */
const said = (which: (code: string) => boolean) =>
  plugin.issues.value
    .filter((e) => which(e.code))
    .map((e) => e.source)
    .sort();

describe('the formats port', () => {
  it('F-CMD-8: `run` reads a target field through the target reader; a broken query is `invalid` on its field', async () => {
    expect(await plugin.commands.run('menu-test.pick', { target: 'protein' })).toMatchObject({ ok: true });
    expect(await plugin.commands.run('menu-test.pick', { target: 'A:12-40' })).toMatchObject({ ok: true });
    const broken = await plugin.commands.run('menu-test.pick', { target: '(sel.atom.atoms' });
    expect(broken).toMatchObject({ ok: false, code: 'invalid', field: 'target' });
  });

  it("a part's format is the same port: `run` checks it, the sentence completes it", async () => {
    expect(await plugin.commands.run('menu-test.pick', { target: 'all', color: 'blue' })).toMatchObject({
      ok: false,
      code: 'invalid',
      field: 'color',
      message: 'Not a color',
    });
    const invocation = plugin.commands.open('menu-test.pick');
    expect(invocation.kind).toBe('form');
    if (invocation.kind !== 'form') return;
    invocation.invocation.focus('color');
    expect(invocation.invocation.choices.value?.items.map((c) => c.value)).toContain('#ff0000');
    plugin.commands.close();
  });

  it('target completions: the live words, the keywords, examples to fill on an empty field', () => {
    const empty = TargetFormat.complete('', ctx());
    expect(empty.map((c) => c.value).slice(0, 3)).toEqual(['selection', 'focus', 'all']);
    expect(empty.filter((c) => c.fill).map((c) => c.value)).toEqual(['A:12-40', 'A:12-40.CA']);
    const lig = TargetFormat.complete('lig', ctx());
    expect(lig[0]).toMatchObject({ value: 'ligand' });
    expect(TargetFormat.complete('zzzz', ctx())).toEqual([]);
    expect(TargetFormat.hint?.(ctx())).toContain('A:12-40');
  });

  it('a target check: a reading is ok as typed, an empty text and a broken query say why', () => {
    expect(TargetFormat.check(' ligand ', ctx())).toEqual({ ok: true, value: 'ligand' });
    expect(TargetFormat.check('', ctx())).toMatchObject({ ok: false });
    expect(TargetFormat.check('(sel.atom.atoms', ctx())).toMatchObject({ ok: false });
  });

  it('a format named twice fails creation, naming both owners', async () => {
    const twice: StructFeature = { id: 'menu-twice', title: 'Twice', menu: { formats: { target: color } } };
    await expect(testStructPlugin({ features: [twice] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-format',
      data: { name: 'target', owners: ['core', 'menu-twice'] },
    });
  });
});

describe('groups, prefixes and forms', () => {
  it('F-CMD-2: a group only for three or more commands at any depth (a shared argument keeps its group)', () => {
    expect(groupIds()).toEqual(['menu-test.big', 'menu-test.mode']);
    const top = plugin.commands.children(undefined).commands.map((m) => m.command.id);
    // a group too small to show: its commands browse as ungrouped ones
    expect(top).toEqual(expect.arrayContaining(['menu-test.d', 'menu-test.e']));
    expect(top).not.toContain('menu-test.a');
    expect(top).not.toContain('menu-test.f');
  });

  it('the menu model holds its minimum; released in any order, the latest still held applies', () => {
    const all = createStructMenu(plugin, { groupMin: 0 });
    expect(groupIds()).toEqual(['menu-test.big', 'menu-test.inner', 'menu-test.small', 'menu-test.mode']);
    const two = createStructMenu(plugin, { groupMin: 2 });
    expect(groupIds()).toEqual(['menu-test.big', 'menu-test.small', 'menu-test.mode']);
    all.dispose();
    expect(groupIds()).toEqual(['menu-test.big', 'menu-test.small', 'menu-test.mode']);
    two.dispose();
    expect(groupIds()).toEqual(['menu-test.big', 'menu-test.mode']);
  });

  it('before any menu model: no formats port (each command’s `check` holds), every group as declared', async () => {
    const q = (await testStructPlugin({ features: [Menus] })) as StructPluginInternals;
    try {
      expect(await q.commands.run('menu-test.pick', { target: 'all', color: 'blue' })).toMatchObject({ ok: true });
      q.commands.children(undefined);
      expect(mine(q.commands.groups.value)).toEqual([
        'menu-test.big',
        'menu-test.inner',
        'menu-test.small',
        'menu-test.mode',
      ]);
      createStructMenu(q);
      expect(await q.commands.run('menu-test.pick', { target: 'all', color: 'blue' })).toMatchObject({
        ok: false,
        field: 'color',
      });
    } finally {
      await q.dispose();
    }
  });

  it('a lazy part that loads joins the formats and every menu’s prefixes', async () => {
    const loaded = {
      id: 'menu-loaded',
      title: 'Loaded',
      menu: { formats: { 'hex-loaded': color }, prefixes: () => [prefix('%', 'Loaded')] },
    };
    // its own plugin: the file's keeps its parts
    const q = (await testStructPlugin({ features: [Second] })) as StructPluginInternals;
    try {
      const m = createStructMenu(q);
      expect(m.prefixes.map((p) => p.char)).toEqual(['@', '#']);
      q.menuHost.add([loaded]);
      expect(m.prefixes.map((p) => p.char)).toEqual(['@', '#', '%']);
      expect(q.menuHost.formats.get('hex-loaded')).toBe(color);
      expect(() => q.menuHost.add([{ ...loaded, id: 'menu-again' }])).toThrow(
        expect.objectContaining({ code: 'struct.compose.duplicate-format' }),
      );
    } finally {
      await q.dispose();
    }
  });

  it('a stub prefix the loaded part does not bring: its row goes once the part loads (no "Loading…" left)', async () => {
    const q = await testStructPlugin({
      extensions: [
        {
          id: 'menu-stub',
          title: 'Stub',
          stub: { prefixes: [{ char: '~', title: 'Tilde' }] },
          load: async () => ({ id: 'menu-stub', title: 'Stub', version: '1' }),
        },
      ],
    });
    try {
      const m = createStructMenu(q);
      const tilde = m.prefixes.find((p) => p.char === '~')!;
      expect(tilde.items('x').map((i) => i.label)).toEqual(['Loading Stub…']);
      expect((await q.extensions.load('menu-stub')).ok).toBe(true);
      expect(tilde.items('x')).toEqual([]);
      m.dispose();
    } finally {
      await q.dispose();
    }
  });

  it("F-CMD-9: prefixes are the parts' then the host's; a taken char is said and left out, a throw too", () => {
    const menu = createStructMenu(plugin, { prefixes: [prefix('#', 'Host snapshots'), prefix('pymol ', 'PyMOL')] });
    expect(menu.prefixes.map((p) => `${p.char} ${p.title}`)).toEqual(['@ Nodes', '# Snapshots', 'pymol  PyMOL']);
    expect(said((c) => c === 'struct.menu.prefix-taken')).toEqual(['host', 'menu-second']);
    expect(said((c) => c === 'struct.menu.prefix-failed')).toEqual(['menu-throwing']);
    menu.dispose();
  });

  it("rows from plain text are the parts' in composition order; a throw is said once and left out", () => {
    const menu = createStructMenu(plugin);
    expect(menu.rowsOf('something').map((i) => i.id)).toEqual(['first', 'second']);
    menu.rowsOf('something');
    expect(said((c) => c === 'struct.menu.rows-failed')).toEqual(['menu-throwing']);
    menu.dispose();
  });

  it('F-CMD-4: a command’s own form by id, found only while the command is registered', () => {
    const menu = createStructMenu(plugin, { forms: { 'menu-test.pick': 'pick-form', 'gone.command': 'nothing' } });
    expect(menu.formOf('menu-test.pick')).toBe('pick-form');
    expect(menu.formOf('gone.command')).toBeUndefined();
    expect(menu.formOf('toString')).toBeUndefined();
    expect(menu.formIds()).toEqual(['menu-test.pick']);
    menu.dispose();
  });
});

describe('the menu over the default spec', () => {
  it('settles: one publish of the lists after `want()`, none after (no microtask loop)', async () => {
    const { DefaultStructPluginSpec } = await import('../../spec-default.js');
    const plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
    const menu = createStructMenu(plugin, {});
    let publishes = 0;
    const stop = plugin.commands.commands.listen(() => publishes++);
    const release = plugin.commands.want();
    try {
      // what a loop would do in microtasks: bounded here, so a loop fails instead of hanging
      await new Promise((r) => setTimeout(r, 0));
      expect(publishes).toBeLessThanOrEqual(1);
      const settled = publishes;
      await new Promise((r) => setTimeout(r, 0));
      expect(publishes).toBe(settled);
    } finally {
      release();
      stop();
      menu.dispose();
      await plugin.dispose();
    }
  });

  it('a registration that throws is tried again at the next make: the groups are made only once registered', async () => {
    const plugin = await testStructPlugin();
    const groups = new MenuGroups(plugin.commands);
    const errors = vi.spyOn(console, 'error').mockImplementation(() => {});
    try {
      const mine = { id: 'retry-test', title: 'Retry' };
      // the id taken by another registration: the make's registration throws (logged by the registry)
      const taken = plugin.commands.registerGroups([{ id: 'retry-test', title: 'Taken' }]);
      groups.setMin(0);
      groups.set([mine]);
      plugin.commands.children(undefined);
      expect(errors).toHaveBeenCalled();
      expect(plugin.commands.groups.value).not.toContain(mine);
      taken();
      // a change that keeps the same shown groups: made again, since they never were registered
      groups.set([mine]);
      plugin.commands.children(undefined);
      expect(plugin.commands.groups.value).toContain(mine);
    } finally {
      errors.mockRestore();
      groups.dispose();
      await plugin.dispose();
    }
  });
});
