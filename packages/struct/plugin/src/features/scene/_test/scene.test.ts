/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { PluginStateObject } from '@molstar/plugin/state/objects';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { DefaultSceneConfig } from '../../../models/scene-config.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
// each test from one fresh load: the tests run shuffled too
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const drawn = (ref: string) => {
  const obj = p.engine.state.data.cells.get(ref)!.obj;
  if (!PluginStateObject.isRepresentation3D(obj)) throw new Error('not drawn');
  return obj.data.repr.state.visible;
};

describe('scene.set-visibility', () => {
  it('sets the eye; the same call twice changes nothing and says so (EC-9)', async () => {
    const hide = await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    expect(hide).toMatchObject({ changed: true, undoable: true });
    expect(p.models.scene.get(one.cartoon)?.visible).toBe(false);
    expect(drawn(one.cartoon)).toBe(false);
    const again = await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    expect(again.changed).toBe(false);
    expect(again.message).toContain('already hidden');
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
    expect(drawn(one.cartoon)).toBe(true);
  });

  it("hiding a structure hides its descendants' drawing without changing their eyes; showing restores them", async () => {
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('scene.set-visibility', { node: one.structure, visible: false });
    expect(p.models.scene.get(one.polymer)?.visible).toBe(true);
    expect(drawn(one.cartoon)).toBe(false);
    await p.run('scene.set-visibility', { node: one.cartoon, visible: true });
    expect(p.models.scene.get(one.cartoon)?.visible).toBe(true);
    expect(drawn(one.cartoon)).toBe(false);
    await p.run('scene.set-visibility', { node: one.structure, visible: true });
    expect(drawn(one.cartoon)).toBe(true);
  });

  it('a node that is not there is not-found', async () => {
    await expect(p.run('scene.set-visibility', { node: 'nope', visible: false })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('is a commit, or view state with `scene.visibilityUndoable` off', async () => {
    expect(p.command('scene.set-visibility')!.effect).toBe('commit');
    const config = DefaultSceneConfig();
    const q = await sceneTestPlugin({ config: { ...config, scene: { ...config.scene, visibilityUndoable: false } } });
    expect(q.command('scene.set-visibility')!.effect).toBe('view');
    q.dispose();
  });
});

describe('scene.describe', () => {
  it('says the scene in words, node by node, and the hidden cells on request (F-SCENE-9)', async () => {
    const text = (await p.run<string>('scene.describe')).data!;
    expect(text.split('\n')).toEqual([
      `structure '1CBS' (${one.structure})`,
      `  component 'Polymer' (${one.polymer})`,
      `    representation 'Cartoon' (${one.cartoon})`,
    ]);
    const hidden = (await p.run<string>('scene.describe', { hidden: true })).data!;
    expect(hidden).toContain('hidden cells: ');
    expect(hidden).toContain(one.model);
    expect(p.command('scene.describe')).toMatchObject({ effect: 'read', safe: true });
  });

  it('says nothing is loaded on an empty scene', async () => {
    const q = await sceneTestPlugin();
    expect((await q.run<string>('scene.describe')).data).toBe('Nothing loaded.');
    q.dispose();
  });
});

describe("the Components group's eye (F-SCENE-2)", () => {
  it('hides the shown components and restores exactly those', async () => {
    const water = (await p.run<{ ref: string }>('component.add', { target: 'water' })).data!.ref;
    await p.run('component.set-visibility', { ref: water, visible: false });
    const group = `${one.structure}/components`;
    expect((await p.run('scene.set-visibility', { node: group, visible: false })).changed).toBe(true);
    expect(p.models.scene.get(one.polymer)?.visible).toBe(false);
    expect((await p.run('scene.set-visibility', { node: group, visible: false })).changed).toBe(false);
    expect((await p.run('scene.set-visibility', { node: group, visible: true })).changed).toBe(true);
    expect(p.models.scene.get(one.polymer)?.visible).toBe(true);
    expect(p.models.scene.get(water)?.visible).toBe(false);
    expect(p.models.scene.get(one.structure)?.tags).toEqual([]);
  });
});

describe('undo and rollback re-derive the scene', () => {
  const steps = () => p.models.history.steps.value.length;

  it("a structure's eye, the Components group's eye and a switch each undo to the scene they left", async () => {
    await p.run('scene.set-visibility', { node: one.structure, visible: false });
    expect(p.models.scene.get(one.structure)?.visible).toBe(false);
    await p.run('history.undo');
    expect(p.models.scene.get(one.structure)?.visible).toBe(true);

    await p.run('scene.set-visibility', { node: `${one.structure}/components`, visible: false });
    expect(p.models.scene.get(one.polymer)?.visible).toBe(false);
    await p.run('history.undo');
    expect(p.models.scene.get(one.polymer)?.visible).toBe(true);
    expect((await p.run('scene.set-visibility', { node: `${one.structure}/components`, visible: true })).changed).toBe(
      false,
    );

    const version = p.models.scene.get(one.structure)!.version;
    await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
    expect(p.models.scene.get(one.structure)!.version).not.toBe(version);
    await p.run('history.undo');
    expect(p.models.scene.roots.value.map((n) => n.id)).toEqual([one.structure]);
    expect(p.models.scene.children(one.structure, 'components').value.map((n) => n.id)).toEqual([one.polymer]);
    expect(p.models.scene.children(one.polymer).value.map((n) => n.id)).toEqual([one.cartoon]);
  });

  it('a group that fails rolls back: what it added is gone from the scene, and no step', async () => {
    const before = steps();
    const r = await p.plugin.commands.group('Add and fail', async ({ run }) => {
      await run('component.add', { target: 'water', label: 'Water' });
      expect(p.models.scene.children(one.structure, 'components').value).toHaveLength(2);
      throw new Error('no');
    });
    expect(r.ok).toBe(false);
    await p.settle();
    expect(p.models.scene.children(one.structure, 'components').value.map((n) => n.id)).toEqual([one.polymer]);
    expect(steps()).toBe(before);
  });
});
