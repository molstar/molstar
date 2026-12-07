/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Selection } from '../../features/selection/index.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import type { StructFeatureContext } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { createStructMenu } from '../menu.js';
import { isGeneratedId } from '../menu-generated.js';

// Generated commands (plugin › Commands › Generated): the selection's per chain and entity of the current structures,
// made on the first read after the scene changed, accepted by id before anything is loaded (EC-10).
let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection] });
});
afterAll(() => p.dispose());

const commands = () => p.plugin.commands;
const atoms = () => p.models.selection.summary.value.count.atoms;
const generatedIds = () =>
  commands()
    .query('select')
    .matches.map((m) => m.command.id)
    .filter((id) => /^selection\.set\.(chain|entity)\./.test(id))
    .sort();

describe('generated commands', () => {
  it('an id is `<base>.<kind>.<key>` under a declared prefix, with a key', () => {
    expect(isGeneratedId(['selection.set.chain'], 'selection.set.chain.A')).toBe(true);
    expect(isGeneratedId(['selection.set.chain'], 'selection.set.chain.')).toBe(false);
    expect(isGeneratedId(['selection.set.chain'], 'selection.set.chainA')).toBe(false);
  });

  it('EC-10: before anything is loaded none is made, and a binding naming one is accepted', async () => {
    await clearScene(p.engine);
    await p.settle();
    expect(commands().get('selection.set.chain.A')).toBeUndefined();
    const before = p.plugin.issues.value.length;
    await p.plugin.behaviors.update('core.behavior.pointer-bindings', {
      table: { 'pae.click+alt': 'selection.set.chain.A' },
    });
    expect(p.plugin.issues.value.slice(before).map((i) => i.code)).not.toContain('struct.binding.missing-command');
  });

  // one test from load to clear: the file's tests run shuffled too
  it('F-CMD-11: loaded, one per chain and entity, made on demand; each selects what its id names', async () => {
    await clearScene(p.engine);
    await load1cbs(p.engine);
    await p.settle();
    expect(generatedIds()).toEqual([
      'selection.set.chain.A',
      'selection.set.entity.1',
      'selection.set.entity.2',
      'selection.set.entity.3',
    ]);
    expect(commands().get('selection.set.entity.2')?.title).toBe('Select entity 2: RETINOIC ACID');
    const r = await commands().run('selection.set.entity.2');
    expect(r).toMatchObject({ ok: true });
    // retinoic acid: 22 atoms
    expect(atoms()).toBe(22);
    expect(await commands().run('selection.set.chain.A')).toMatchObject({ ok: true });
    expect(atoms()).toBeGreaterThan(22);

    // their groups, in a menu model: Select › By entity (three), By chain hidden (one command, under the minimum)
    const menu = createStructMenu(p.plugin);
    commands().children(undefined);
    const ids = commands().groups.value.map((g) => g.id);
    expect(ids).toEqual(expect.arrayContaining(['select', 'select.by-entity']));
    expect(ids).not.toContain('select.by-chain');
    expect(
      commands()
        .children('select.by-entity')
        .commands.map((m) => m.command.id),
    ).toHaveLength(3);
    menu.dispose();

    // the scene cleared: made again on the next read, none left
    await clearScene(p.engine);
    await p.settle();
    expect(commands().get('selection.set.chain.A')).toBeUndefined();
    expect(generatedIds()).toEqual([]);
  });

  it('EC-10: an override of a generated id is accepted at creation and applied when it is made', async () => {
    const q = await testStructPlugin({
      features: [Selection],
      overrides: { 'selection.command.selection.set.chain.A': { title: 'Chain A, the protein' } },
    });
    try {
      expect(q.commands.registered('selection.set.chain.A')).toBeUndefined();
    } finally {
      await q.dispose();
    }
    await expect(
      testStructPlugin({ features: [Selection], overrides: { 'selection.command.selection.set.nothing.A': null } }),
    ).rejects.toMatchObject({ code: 'struct.compose.unknown-override' });
  });

  it('an override applies when made', async () => {
    const r = await testStructPlugin({
      features: [Selection],
      overrides: { 'selection.command.selection.set.entity.2': { title: 'The ligand' } },
    });
    try {
      await load1cbs((r as unknown as SceneTestPlugin['plugin']).host.engine);
      await r.settle({ frames: false });
      expect(r.commands.get('selection.set.entity.2')?.title).toBe('The ligand');
    } finally {
      await r.dispose();
    }
  });

  it('EC-390: a binding to an id no declared prefix can make (a typo, a key of another shape) is still said', async () => {
    const before = p.plugin.issues.value.filter((i) => i.code === 'struct.binding.missing-command').length;
    await p.plugin.behaviors.update('core.behavior.pointer-bindings', {
      table: { 'pae.click+alt+shift': 'selection.set.chian.A', 'pae.dblclick+alt': 'selection.set.entity.two' },
    });
    const said = p.plugin.issues.value.filter((i) => i.code === 'struct.binding.missing-command');
    expect(said.length).toBe(before + 1);
    expect(said.at(-1)?.message).toContain('selection.set.chian.A');
    expect(said.at(-1)?.message).toContain('selection.set.entity.two');
  });

  it('an override of an id another part registers fails creation, a prefix or not', async () => {
    await expect(
      testStructPlugin({ features: [Selection], overrides: { 'selection.command.camera.reset': { title: 'x' } } }),
    ).rejects.toMatchObject({ code: 'struct.compose.unknown-override' });
  });

  it('a declared prefix over another part’s command fails creation, naming both owners', async () => {
    const greedy = { id: 'greedy', title: 'Greedy', generated: [{ prefix: 'camera' }] };
    await expect(testStructPlugin({ features: [greedy] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-command',
      data: { owners: ['camera', 'greedy'] },
    });
  });

  it('a lazy part’s prefixes count before it loads; a source makes nothing outside its owner’s', async () => {
    const stub = {
      id: 'later',
      title: 'Later',
      stub: { generated: [{ prefix: 'later.pick' }] },
      load: async () => ({ id: 'later', title: 'Later' }),
    };
    const stray = {
      id: 'stray',
      title: 'Stray',
      generated: [{ prefix: 'stray.pick' }],
      init(ctx: StructFeatureContext) {
        const lazy = ctx.generated.register({
          make: () => [
            { id: 'stray.pick.a', title: 'A', category: 'T', effect: 'view' as const, run: async () => ({}) },
            { id: 'other.pick.b', title: 'B', category: 'T', effect: 'view' as const, run: async () => ({}) },
          ],
        });
        return () => lazy.dispose();
      },
    };
    const q = await testStructPlugin({
      extensions: [stub],
      features: [stray],
      overrides: { 'later.command.later.pick.x': { title: 'X' } },
    });
    try {
      expect(q.commands.get('stray.pick.a')).toBeDefined();
      expect(q.commands.get('other.pick.b')).toBeUndefined();
    } finally {
      await q.dispose();
    }
  });
});
