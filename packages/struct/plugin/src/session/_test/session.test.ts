/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { hashNode } from '@molstar/core/repr/tree';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { StructFeature } from '../../spec.js';
import { bandKinds } from '../../features/sequence/band.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { MinimalStructPluginSpec } from '../../spec-minimal.js';
import type { SavedFile, SessionOpenReport } from '../index.js';
import { sessionCodecs } from '../io.js';
import { refToId } from '../ref-id.js';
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
  it('the named views and the sequence bands are levels: saved, opened, an open undone takes them back', async () => {
    const one = await load1cbs(a.engine);
    await a.settle();
    await a.run('camera.set', { camera: { position: [0, 0, 80] } });
    await a.run('camera.save-view', { name: 'Front' });
    await a.run('sequence.set-chains', { structure: one.structure, chains: ['A'] });
    const views = a.models.savedViews.value;
    const file = await save(a);
    const text = sessionCodecs.sexpr.print(await treeOf(file.bytes));
    expect(text).toContain('(camera-views');
    expect(text).toContain('(sequence-bands');
    await a.run('session.clear', { confirm: true });
    await clearScene(a.engine);
    await a.run('camera.save-view', { name: 'Other' });
    await open(a, file);
    expect(a.models.savedViews.value).toEqual(views);
    expect(a.models.sequence.band(one.structure).chains).toEqual(['A']);
    await a.run('history.undo');
    expect(a.models.savedViews.value.map((v) => v.name)).toEqual(['Other']);
  });

  it("a band of an older session saying `everything` (v5's Everything) opens as every kind", async () => {
    const one = await load1cbs(a.engine);
    await a.settle();
    // the band as an older session saved it: `everything`, no `kinds`
    const { kinds: _, ...band } = a.models.sequence.band(one.structure);
    const model = a.models.sequence as unknown as { setBands(b: ReadonlyMap<string, object>): void };
    model.setBands(new Map([[one.structure, { ...band, everything: true }]]));
    const file = await save(a);
    await a.run('session.clear', { confirm: true });
    await clearScene(a.engine);
    await open(a, file);
    expect(bandKinds(a.models.sequence.band(one.structure))).toEqual(['ligands', 'ions', 'water', 'sugars']);
    // a kinds change writes `kinds`, the older word dropped
    await a.run('sequence.set-kinds', { structure: one.structure, kinds: ['ligands'] });
    expect(a.models.sequence.band(one.structure)).toMatchObject({ kinds: ['ligands'] });
    expect(a.models.sequence.band(one.structure).everything).toBeUndefined();
  });

  it('a band saved before the kinds (no `kinds`) opens as it was: the polymers alone', async () => {
    const one = await load1cbs(a.engine);
    await a.settle();
    expect(bandKinds(a.models.sequence.band(one.structure))).toEqual(['ligands']);
    const { kinds: _, ...band } = a.models.sequence.band(one.structure);
    const model = a.models.sequence as unknown as { setBands(b: ReadonlyMap<string, object>): void };
    model.setBands(new Map([[one.structure, band]]));
    const file = await save(a);
    await a.run('session.clear', { confirm: true });
    await clearScene(a.engine);
    await open(a, file);
    expect(bandKinds(a.models.sequence.band(one.structure))).toEqual([]);
  });

  it('EC-141: a band and a named view saved by the default spec, opened by the minimal and saved again, equal by value', async () => {
    const one = await load1cbs(a.engine);
    await a.settle();
    await a.run('camera.save-view', { name: 'Front' });
    await a.run('sequence.set-chains', { structure: one.structure, chains: ['A'] });
    const first = await save(a);
    const report = await open(b, first);
    // the band's feature is absent: its level kept as it was, said once
    expect(report.issues.filter((i) => i.code === 'struct.session.unknown-kind')).toHaveLength(1);
    expect(b.models.savedViews.value.map((v) => v.name)).toEqual(['Front']);
    const again = await save(b);
    const [x, y] = [await treeOf(first.bytes), await treeOf(again.bytes)];
    expect(sessionCodecs.sexpr.print(y)).toBe(sessionCodecs.sexpr.print(x));
  });

  it('a session saved without `camera` leaves the named views as they are', async () => {
    await load1cbs(a.engine);
    await a.settle();
    await a.run('camera.save-view', { name: 'Front' });
    const file = await save(a, { include: ['data', 'scene'] });
    expect(sessionCodecs.sexpr.print(await treeOf(file.bytes))).not.toContain('(camera-views');
    await a.run('camera.save-view', { name: 'Other' });
    await open(a, file);
    expect(a.models.savedViews.value.map((v) => v.name)).toEqual(['Front', 'Other']);
  });

  it('EC-316: the palette is saved with the scene; a session with the scene and no palette (v5’s) opens with `config.themes.palette.legacy`', async () => {
    const palette = () =>
      (a.plugin.models as unknown as { looks: { palette: { value: unknown } } }).looks.palette.value;
    await load1cbs(a.engine);
    await a.settle();
    expect(palette()).toBe(a.plugin.config.themes.palette.default);
    const v5 = JSON.stringify({
      ...a.engine.state.getSnapshot({ camera: false, canvas3d: false, durationInMs: undefined }),
      version: '5.13.1',
    });
    await a.run('representation.set-palette', { palette: 'colorblind' });
    const withPalette = await save(a);
    expect(sessionCodecs.sexpr.print(await treeOf(withPalette.bytes))).toContain('(palette');
    // without the scene: no palette in it
    const dataOnly = await save(a, { include: ['data'] });
    expect(sessionCodecs.sexpr.print(await treeOf(dataOnly.bytes))).not.toContain('(palette');
    await a.run('session.clear', { confirm: true });
    // a cleared session's palette is a new scene's
    expect(palette()).toBe(a.plugin.config.themes.palette.default);
    await open(a, withPalette);
    expect(palette()).toBe('colorblind');
    // a data-only session leaves the palette as it is
    await open(a, dataOnly);
    expect(palette()).toBe('colorblind');
    // v5's session (a scene, no palette): the legacy one
    await a.run('session.open', { data: v5 });
    expect(palette()).toBe(a.plugin.config.themes.palette.legacy);
    // the open is one step: undone, the palette before it
    await a.run('history.undo');
    expect(palette()).toBe('colorblind');
  });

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
    // a ref is an id through the session's rule (a ref starting with `-` is written `r_…`)
    expect(text).toContain(`(structure-representation-3d ${refToId(one.cartoon)}`);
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
    await expect(a.run('session.open', { data: 'x', url: 'y' })).rejects.toMatchObject({
      code: 'struct.session.source',
    });
  });

  it('bytes that are not a session change nothing', async () => {
    await expect(a.run('session.open', { data: '{"hello": 1}' })).rejects.toMatchObject({
      code: 'struct.session.not-a-session',
    });
    await expect(a.run('session.open', { data: 'not json' })).rejects.toMatchObject({
      code: 'struct.session.not-a-session',
    });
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

  it('what an open cannot make: a missing held file, a failing cell, an unknown behavior; the rest opens', async () => {
    const data = JSON.stringify({
      kind: 'session',
      params: { version: '1.0.0' },
      children: [
        {
          kind: 'data',
          children: [
            { kind: 'raw-data', id: 'raw', params: { data: { _asset: 'a1' } } },
            { kind: 'download', id: 'dl', params: { url: 'https://example.org/none.cif', isBinary: false } },
            { kind: 'create-group', id: 'g', params: { label: 'A' } },
          ],
        },
        { kind: 'behaviors', children: [{ kind: 'behavior', id: 'nobody', params: { params: { x: 1 } } }] },
        {
          kind: 'assets',
          children: [{ kind: 'asset', id: 'a1', params: { source: 'file', encoding: 'text', held: false } }],
        },
      ],
    });
    const r = (await a.run<SessionOpenReport>('session.open', { data })).data!;
    const codes = r.issues.map((i) => i.code);
    expect(codes).toContain('struct.session.missing-asset');
    expect(codes).toContain('struct.session.cell-failed');
    expect(codes).toContain('struct.session.unknown-behavior');
    expect(r).toMatchObject({ opened: true, cells: 1, placeholders: 2 });
    expect(a.engine.state.data.cells.get('g')?.status).toBe('ok');
  });

  it('a save names only what it can: its levels, and a file (storage is not here yet)', async () => {
    await expect(a.run('session.save', { include: ['nope'] })).rejects.toMatchObject({
      code: 'struct.session.unknown-level',
    });
    await expect(a.run('session.save', { to: 'storage' })).rejects.toMatchObject({
      code: 'struct.session.unsupported',
    });
  });
});

describe('the held bytes bound', () => {
  it('an archive past config.session.maxHeldBytes fails naming its largest files', async () => {
    const p = await sessionTestPlugin({ config: { session: { maxHeldBytes: 1000 } } });
    try {
      await load1cbs(p.engine);
      await expect(p.run('session.save', { form: 'archive' })).rejects.toMatchObject({
        code: 'struct.session.too-large',
      });
      // the tree form is offered instead
      expect((await p.run<SavedFile>('session.save', { form: 'tree' })).data!.name).toBe('session.molsj');
    } finally {
      await p.dispose();
    }
  });
});

describe('the saved file’s name', () => {
  it('a title with path or reserved characters: each run replaced by "-", the extension added; an empty one is "session" (EC-147)', async () => {
    await load1cbs(a.engine);
    expect((await save(a, { form: 'tree', title: 'a/b\\c:d*e?"f<g>h|i' })).name).toBe('a-b-c-d-e-f-g-h-i.molsj');
    expect((await save(a, { form: 'archive', title: '  my  run / 2 ' })).name).toBe('my-run-2.molsx');
    // a unicode letter and a dot stay; a name of nothing else is "session"
    expect((await save(a, { form: 'tree', title: 'Müller v1.2' })).name).toBe('Müller-v1.2.molsj');
    expect((await save(a, { form: 'tree', title: '///' })).name).toBe('session.molsj');
    expect((await save(a, { form: 'tree', title: '' })).name).toBe('session.molsj');
  });
});
