/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { sayGesture } from '../gesture-words.js';
import { statusBridge } from '../status.js';
import { defaultPlugin, load1cbs, labelsOf } from './fixture.js';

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
    run: (id, args = {}, options) =>
      (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<never> }).run(id, args, {
        origin: 'person',
        ...options,
      }),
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

  it("a parent's press says the row pressed in the status line; a leaf's says its own, undo offered", async () => {
    const m = make();
    const bridge = statusBridge(plugin);
    try {
      await load1cbs(plugin);
      await tick();
      const said = () => bridge.status.current.value;
      const structure = plugin.models.scene.get(components(m).structure!)!.label;
      const comp = kindRow(m, 'component');
      const label = plugin.models.scene.get(comp.id!)!.label;
      await m.toggleVisible(comp);
      await tick();
      expect(said()?.text).toBe(`Hidden '${label}'`);
      expect(labelsOf(plugin, said()?.actions)).toContain('Undo');
      await m.toggleVisible(comp);
      await tick();
      expect(said()?.text).toBe(`Shown '${label}'`);
      await m.toggleVisible(components(m));
      await tick();
      expect(said()?.text).toBe(`Hidden the components of '${structure}'`);
      await m.toggleVisible(components(m));
      await tick();
      expect(said()?.text).toBe(`Shown the components of '${structure}'`);
      // a leaf's press, as it was
      const repr = kindRow(m, 'representation');
      await m.toggleVisible(repr);
      await tick();
      expect(said()?.text).toMatch(/^(Hidden|Shown) '/);
    } finally {
      bridge.dispose();
    }
  });

  it('what a command composes says nothing of its own: a preset is told once, from its row in the menu too', async () => {
    const bridge = statusBridge(plugin);
    const said: string[] = [];
    const off = bridge.status.current.subscribe((x) => {
      if (x) said.push(x.text);
    });
    try {
      await load1cbs(plugin);
      await tick();
      said.length = 0;
      const run = (id: string, args: object) =>
        (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, args, {
          origin: 'person',
        });
      await run('structure.apply-preset', { preset: 'atomic-detail', mode: 'replace' });
      expect([...new Set(said)]).toEqual(['Preset: Atomic detail']);
      said.length = 0;
      // the row is a command that runs the one that changes the scene
      await run('structure.apply-preset.polymer-cartoon', { mode: 'replace' });
      await tick();
      expect([...new Set(said)]).toEqual(['Preset: Polymer cartoon']);
    } finally {
      off.unsubscribe();
      bridge.dispose();
    }
  });

  it('a coloring under a part’s own color offers Clear in its message: that color goes, one undo', async () => {
    const bridge = statusBridge(plugin);
    try {
      await load1cbs(plugin);
      await tick();
      const run = (id: string, args: object) =>
        (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, args, {
          origin: 'person',
        });
      const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
      const layers = () => plugin.models.looks.layers(structure).value.length;
      const color = (theme: string) => run('representation.color-by', { target: 'polymer', theme });
      const clear = () =>
        bridge.status.current.value?.actions?.find((a) => a.command === 'representation.clear-layers');
      await color('sequence-id');
      expect(clear()).toBeUndefined();
      await run('representation.color', { target: 'polymer', color: 'red' });
      await color('chain-id');
      expect(bridge.status.current.value?.text).toContain('lies over it');
      await run(clear()!.command!, clear()!.values as object);
      expect(layers()).toBe(0);
      await run('history.undo', {});
      expect(layers()).toBe(1);
      await run('history.redo', {});
    } finally {
      bridge.dispose();
    }
  });

  it('a gesture with words where a run failed: a later success says nothing, the failure stays the line', async () => {
    const m = make();
    const bridge = statusBridge(plugin);
    try {
      await load1cbs(plugin);
      await tick();
      const comp = kindRow(m, 'component');
      const run = (args: object, o: object) =>
        (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(
          'scene.set-visibility',
          args,
          { origin: 'person', ...o },
        );
      const done = sayGesture(plugin, 'g:1', "Hidden 'All'");
      await run({ node: 'no-such-node', visible: false }, { gesture: 'g:1' });
      const failure = bridge.status.current.value?.text;
      expect(failure).toBeTruthy();
      await run({ node: comp.id, visible: false }, { gesture: 'g:1' });
      done();
      expect(plugin.models.scene.get(comp.id!)!.visible).toBe(false);
      expect(bridge.status.current.value?.text).toBe(failure);
    } finally {
      bridge.dispose();
    }
  });

  it('a press stays one undo step with another commit asked right after it', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const [comp, other] = m.rows.value.filter((r) => r.kind === 'component');
    const scene = plugin.models.scene;
    const before = steps();
    const press = m.toggleVisible(comp);
    const next = plugin.commands.run('scene.set-visibility', { node: other.id, visible: false });
    await Promise.all([press, next]);
    await tick();
    expect(steps()).toBe(before + 2);
    const reprs = scene.children(comp.id!).value;
    expect(reprs.length).toBeGreaterThan(0);
    expect([comp.id!, ...reprs.map((r) => r.id)].map((id) => scene.get(id)!.visible)).toEqual(
      new Array(1 + reprs.length).fill(false),
    );
    // the other's step undone, then the press's whole: one step
    await plugin.commands.run('history.undo');
    await plugin.commands.run('history.undo');
    await tick();
    expect([comp.id!, ...reprs.map((r) => r.id)].map((id) => scene.get(id)!.visible)).toEqual(
      new Array(1 + reprs.length).fill(true),
    );
  });

  it('a search pass keeps the cascade: its rows read and press as the tree does', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = kindRow(m, 'representation');
    const comp = kindRow(m, 'component');
    const label = plugin.models.scene.get(comp.id!)!.label;
    m.search(label);
    await tick();
    const hit = m.rows.value.find((r) => r.id === comp.id)!;
    const eye = m.visible(hit)!;
    expect(eye.value).toBe(true);
    await hide(repr.id!);
    await tick();
    // a change during a search is followed
    expect(eye.value).toBe(false);
    await m.toggleVisible(hit);
    await tick();
    expect([plugin.models.scene.get(comp.id!)!.visible, plugin.models.scene.get(repr.id!)!.visible]).toEqual([
      true,
      true,
    ]);
    expect(eye.value).toBe(true);
    // a component made while searching: its eye and press work
    const added = await plugin.commands.run('component.add', { target: 'water', label: label });
    await tick();
    const id = (added as { value?: { ref: string } }).value?.ref ?? (added as { data?: { ref: string } }).data?.ref;
    const row = m.rows.value.find((r) => r.id === id)!;
    expect(row).toBeDefined();
    expect(m.visible(row)!.value).toBe(true);
    await m.toggleVisible(row);
    await tick();
    expect(plugin.models.scene.get(id!)!.visible).toBe(false);
  });

  it('a Components group with no component has no eye', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    expect(m.visible(components(m))).toBeDefined();
    for (const c of m.rows.value.filter((r) => r.kind === 'component'))
      await plugin.commands.run('component.remove', { ref: c.id });
    await tick();
    expect(m.visible(components(m))).toBeUndefined();
  });

  it('a press makes no undo step where hiding is view state (scene.visibilityUndoable off), as a leaf does not', async () => {
    const q = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { scene: { visibilityUndoable: false } } as never,
    });
    try {
      const m2 = new SceneTreeModel({
        plugin: q,
        run: (id, args = {}, options) =>
          (q.commands as unknown as { run(id: string, args: object, o: object): Promise<never> }).run(id, args, {
            origin: 'person',
            ...options,
          }),
      });
      await load1cbs(q);
      await q.settle();
      await new Promise((r) => setTimeout(r, 0));
      const comp = kindRow(m2, 'component');
      const before = q.models.history.steps.value.length;
      await m2.toggleVisible(comp);
      await q.settle();
      expect(q.models.scene.get(comp.id!)!.visible).toBe(false);
      expect(q.models.history.steps.value.length).toBe(before);
      m2.dispose();
    } finally {
      await q.dispose();
    }
  });
});
