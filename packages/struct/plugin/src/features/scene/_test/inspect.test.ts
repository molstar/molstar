/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SceneInspection } from '../inspect.js';

// `scene.inspect` (plugin › Scene › Inspect): the tree's picked row as view state, its node's params and definition
// followed by `models.inspected`, cleared when the node goes (EC-37).

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.run('scene.inspect', { node: null });
  await clearScene(p.engine);
  await p.settle();
  one = await load1cbs(p.engine);
  await p.settle();
});

const inspected = () => p.models.inspected.value;

describe('scene.inspect', () => {
  it('inspects a representation: its node, params and their definition; a view run, no step', async () => {
    const steps = p.models.history.steps.value.length;
    const r = await p.run<SceneInspection>('scene.inspect', { node: one.cartoon });
    expect(r.changed).toBe(true);
    expect(r.data?.node.id).toBe(one.cartoon);
    expect(r.data?.node.kind).toBe('representation');
    expect((r.data?.params as { type: { name: string } }).type.name).toBe('cartoon');
    expect(Object.keys(r.data?.definition ?? {})).toEqual(expect.arrayContaining(['type', 'colorTheme', 'sizeTheme']));
    expect(inspected()).toBe(r.data);
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(p.command('scene.inspect')).toMatchObject({ effect: 'view', safe: true, record: false });
  });

  it('the same node again changes nothing; null inspects none', async () => {
    await p.run('scene.inspect', { node: one.polymer });
    expect((await p.run('scene.inspect', { node: one.polymer })).changed).toBe(false);
    expect((await p.run('scene.inspect', { node: null })).changed).toBe(true);
    expect(inspected()).toBeUndefined();
  });

  it('follows its node: an edit elsewhere is read again', async () => {
    await p.run('scene.inspect', { node: one.cartoon });
    const before = inspected();
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 });
    expect(inspected()).not.toBe(before);
    expect((inspected()?.params as { type: { params: { alpha: number } } }).type.params.alpha).toBe(0.5);
  });

  it('EC-37: the node goes (removed, undone), the inspection closes', async () => {
    await p.run('scene.inspect', { node: one.cartoon });
    await p.run('representation.remove', { ref: one.cartoon });
    expect(inspected()).toBeUndefined();
    // nothing is followed any more: an undo brings the node back, not the inspection
    await p.run('history.undo');
    expect(p.models.scene.get(one.cartoon)).toBeDefined();
    expect(inspected()).toBeUndefined();
  });

  it('a node that is not in the scene is struct.scene.not-found', async () => {
    await expect(p.run('scene.inspect', { node: 'nope' })).rejects.toMatchObject({ code: 'struct.scene.not-found' });
  });
});
