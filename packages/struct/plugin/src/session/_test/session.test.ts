/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { hashNode } from '@molstar/core/repr/tree';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { DefaultStructPluginSpec, MinimalStructPluginSpec, type StructFeature } from '../../spec.js';
import { sessionCodecs, type SavedFile, type SessionOpenReport } from '../index.js';
import { sessionFeatures, sessionTestPlugin, treeOf } from './fixture.js';

// Save, open, clear (plugin › Session): a session round-trips by value; open is one undo step.
let a: SceneTestPlugin;
let b: SceneTestPlugin;
beforeAll(async () => {
  a = await sessionTestPlugin({ features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]) });
  b = await sessionTestPlugin({ features: sessionFeatures(MinimalStructPluginSpec().features as StructFeature[]) });
});
afterAll(async () => {
  await a.dispose();
  await b.dispose();
});
beforeEach(async () => {
  for (const p of [a, b]) {
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
  }
});

const save = async (p: SceneTestPlugin, args: object = {}) => (await p.run<SavedFile>('session.save', args)).data!;
const open = async (p: SceneTestPlugin, file: SavedFile) =>
  (await p.run<SessionOpenReport>('session.open', { file: { name: file.name, bytes: file.bytes } })).data!;

describe('save and open', () => {
  it('a session saved by the default spec opened by the minimal and saved again is equal by value (EC-141)', async () => {
    const one = await load1cbs(a.engine);
    await a.run('scene.set-visibility', { node: one.cartoon, visible: false });
    const first = await save(a);
    expect(first.name).toBe('session.molsx');
    const report = await open(b, first);
    expect(report).toMatchObject({ opened: true, cells: 7, placeholders: 0 });
    // the same refs, the same state
    expect(b.engine.state.data.cells.get(one.cartoon)?.state.isHidden).toBe(true);
    expect(b.models.scene.roots.value.map((n) => n.id)).toEqual([one.structure]);
    const again = await save(b);
    const [x, y] = [await treeOf(first.bytes), await treeOf(again.bytes)];
    expect(sessionCodecs.sexpr.print(y)).toBe(sessionCodecs.sexpr.print(x));
    expect(hashNode(y)).toBe(hashNode(x));
  });

  it('the data level is cells as nodes: kinds the transformers, ids the refs, raw data an asset', async () => {
    const one = await load1cbs(a.engine);
    const tree = await treeOf((await save(a)).bytes);
    const text = sessionCodecs.sexpr.print(tree);
    expect(text).toContain('(raw-data');
    expect(text).toContain(`(structure-representation-3d ${one.cartoon}`);
    expect(text).toContain(':_asset a1');
    const asset = tree.children!.find((c) => c.kind === 'assets')!.children![0];
    expect(asset.params).toMatchObject({ source: 'file', encoding: 'text', held: true });
  });

  it('open is one undo step: undoing it restores the scene before it', async () => {
    await load1cbs(a.engine);
    const file = await save(a);
    const before = b.engine.state.data.cells.size;
    await open(b, file);
    expect(b.engine.state.data.cells.size).toBeGreaterThan(before);
    await b.run('history.undo');
    expect(b.engine.state.data.cells.size).toBe(before);
  });

  it('a held file missing in the tree form: the tree says so on save, and opens with placeholders', async () => {
    await load1cbs(a.engine);
    const tree = await save(a, { form: 'tree' });
    expect(tree.name).toBe('session.molsj');
    expect(tree.issues.map((i) => i.code)).toContain('struct.session.not-held');
    await expect(open(b, tree)).rejects.toMatchObject({ code: 'struct.session.nothing-made' });
  });

  it('clear asks first when something is loaded, and is one undo step', async () => {
    await load1cbs(a.engine);
    await expect(a.run('session.clear')).rejects.toMatchObject({ code: 'struct.session.confirm-required' });
    const r = await a.run('session.clear', { confirm: true });
    expect(r.changed).toBe(true);
    expect(a.models.scene.roots.value).toEqual([]);
    await a.run('history.undo');
    expect(a.models.scene.roots.value.length).toBe(1);
  });

  it('open takes exactly one source: none or two is invalid naming them', async () => {
    const r = await a.plugin.commands.run('session.open', {});
    expect(r.ok ? undefined : r.code).toBe('invalid');
    expect(r.ok ? undefined : r.detail?.code).toBe('struct.session.source');
    await expect(a.run('session.open', { data: 'x', url: 'y' })).rejects.toMatchObject({ code: 'struct.session.source' });
  });

  it('bytes that are not a session change nothing', async () => {
    await expect(a.run('session.open', { data: '{"hello": 1}' })).rejects.toMatchObject({ code: 'struct.session.not-a-session' });
    await expect(a.run('session.open', { data: 'not json' })).rejects.toMatchObject({ code: 'struct.session.not-a-session' });
  });

  it('a newer major version is refused before anything changes', async () => {
    const data = JSON.stringify({ kind: 'session', params: { version: '2.0.0' } });
    await expect(a.run('session.open', { data })).rejects.toMatchObject({ code: 'struct.session.newer' });
  });

  it('a session with a duplicate id across the data level is invalid (ids unique across a level)', async () => {
    const data = JSON.stringify({
      kind: 'session',
      params: { version: '1.0.0' },
      children: [
        {
          kind: 'data',
          children: [
            { kind: 'create-group', id: 'g', params: { label: 'A' }, children: [{ kind: 'create-group', id: 'g' }] },
          ],
        },
      ],
    });
    await expect(a.run('session.open', { data })).rejects.toMatchObject({ code: 'struct.session.invalid' });
  });

  it('a session needing a missing extension: its subtree a placeholder, saved back unchanged; cells keep their state', async () => {
    const data = JSON.stringify({
      kind: 'session',
      params: { version: '1.0.0' },
      children: [
        {
          kind: 'data',
          children: [
            {
              kind: 'create-group',
              id: 'g',
              params: { label: 'A', 'cell:collapsed': true, 'cell:tags': ['x'] },
              children: [{ kind: 'create-group', id: 'r_h_20_i', params: { label: 'B' } }],
            },
            { kind: 'anvil:membrane', id: 'm1', params: { radius: 3 } },
          ],
        },
      ],
    });
    const r = await a.run<SessionOpenReport>('session.open', { data });
    expect(r.data).toMatchObject({ opened: true, cells: 2, placeholders: 1 });
    expect(r.data!.issues.map((i) => i.code)).toContain('struct.session.unknown-kind');
    expect(a.engine.state.data.cells.get('g')?.state.isCollapsed).toBe(true);
    expect(a.engine.state.data.cells.get('g')?.transform.tags).toEqual(['x']);
    expect(a.engine.state.data.cells.get('h i')?.transform.parent).toBe('g');
    expect(a.models.session.placeholders.value.map((p) => p.node.kind)).toEqual(['anvil:membrane']);
    // saved back unchanged
    const text = sessionCodecs.sexpr.print(await treeOf((await save(a, { form: 'tree' })).bytes));
    expect(text).toContain('(anvil:membrane m1 :radius 3)');
    expect(text).toContain('(create-group r_h_20_i');
  });
});
