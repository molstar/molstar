/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// Scene's eyes as a cascade (viewer › Scene › Tree, ui tree §2): a parent reads shown only while it and everything
// under it is shown, a press shows or hides them all as one undo step.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneTreeModel | undefined;
afterEach(async () => {
  model?.dispose();
  model = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  await new Promise((r) => setTimeout(r, 0));
};

const make = () => {
  model = new SceneTreeModel({
    plugin,
    run: (id, args = {}) =>
      (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args),
  });
  return model;
};

const kindRow = (m: SceneTreeModel, kind: string) => m.rows.value.find((r) => r.kind === kind) as SceneRow;
const components = (m: SceneTreeModel) => m.rows.value.find((r) => r.group === 'components') as SceneRow;
const hide = (node: string, visible = false) => plugin.commands.run('scene.set-visibility', { node, visible });
const steps = () => plugin.models.history.steps.value.length;

describe('Scene eyes', () => {
  it('a parent reads shown only while everything under it is shown', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = kindRow(m, 'component');
    const repr = kindRow(m, 'representation');
    const eye = m.visible(comp)!;
    const group = m.visible(components(m))!;
    expect([eye.value, group.value]).toEqual([true, true]);
    await hide(repr.id!);
    await tick();
    // the parents' eyes beside their only child hidden
    expect([eye.value, group.value]).toEqual([false, false]);
    // the parent's own row still draws: it is not dimmed
    expect(m.own(comp)!.value).toBe(true);
    await hide(repr.id!, true);
    await tick();
    expect([eye.value, group.value]).toEqual([true, true]);
  });

  it('a child shown alone under a hidden parent: the parent reads hidden, the child shown', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = kindRow(m, 'component');
    const repr = kindRow(m, 'representation');
    await hide(comp.id!);
    await tick();
    expect(m.visible(comp)!.value).toBe(false);
    expect(m.visible(repr)!.value).toBe(true);
    await hide(repr.id!);
    await hide(repr.id!, true);
    await tick();
    expect(m.visible(comp)!.value).toBe(false);
    expect(m.visible(repr)!.value).toBe(true);
  });

  it('a press on a parent shows all under it when one is hidden, else hides all: one undo step', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = kindRow(m, 'component');
    const repr = kindRow(m, 'representation');
    const scene = plugin.models.scene;
    await hide(repr.id!);
    await tick();
    let before = steps();
    await m.toggleVisible(comp);
    await tick();
    expect([scene.get(comp.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([true, true]);
    expect(m.visible(comp)!.value).toBe(true);
    expect(steps()).toBe(before + 1);
    before = steps();
    await m.toggleVisible(comp);
    await tick();
    expect([scene.get(comp.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([false, false]);
    expect(steps()).toBe(before + 1);
    // one undo puts both back
    await plugin.commands.run('history.undo');
    await tick();
    expect([scene.get(comp.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([true, true]);
    // the Components group's press reaches the representations under its components
    await m.toggleVisible(components(m));
    await tick();
    expect([scene.get(comp.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([false, false]);
    expect(m.visible(components(m))!.value).toBe(false);
    await m.toggleVisible(components(m));
    await tick();
    expect([scene.get(comp.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([true, true]);
  });
});
