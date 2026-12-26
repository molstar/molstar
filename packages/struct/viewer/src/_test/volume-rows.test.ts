/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, load1cbs, submenu } from './fixture.js';

// Scene's volume rows (viewer › Volume › Rows), headless over a real plugin: a map and its representations as nodes
// (type, level in the shared unit, color mark, eye, "…"), a volume's "…" adds a representation; a structure's Density
// offered under Other (EC-119), its eye and menu; the shared unit.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  // the rows alone, no viewer: its views are there as far as they know (`leadsTo`)
  vi.spyOn(plugin.commands, 'offers').mockReturnValue(true);
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneTreeModel | undefined;
let ran: { id: string; args: Record<string, unknown> }[] = [];
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  // the rows' chunks: the volume rows at the first volume, the Density rows at the first structure
  await model?.volumes.loaded;
  await plugin.settle();
  await new Promise((r) => setTimeout(r, 0));
};

function make() {
  model = new SceneTreeModel({
    plugin,
    run: (id, args = {}) => {
      ran.push({ id, args: args as Record<string, unknown> });
      return (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<never> }).run(
        id,
        args,
        { origin: 'person' },
      );
    },
  });
  return model;
}

const lines = (m: SceneTreeModel) =>
  m.rows.value.map((r) => {
    const facts = m.facts(r).value;
    return `${'  '.repeat(r.level)}${m.label(r).value}${facts ? ` · ${facts}` : ''}`;
  });
const find = (m: SceneTreeModel, label: string) => m.rows.value.find((r) => m.label(r).value === label) as SceneRow;

async function loadMap() {
  const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
}

describe('volume rows', () => {
  it('a map is a node, each representation a node under it: its type, level, color mark and eye', async () => {
    const m = make();
    await loadMap();
    await tick();
    expect(lines(m)).toEqual(['Volumes · 1', '  blob.ccp4 · 9 × 9 × 9 · 1.78 Å', '    Isosurface · 1.50 σ']);
    const repr = find(m, 'Isosurface');
    expect(m.icon(repr).value).toBe('surface');
    expect(m.visible(repr)!.value).toBe(true);
    // a uniform color: the mark
    expect(m.color(repr)!.value).toMatch(/^#[0-9a-f]{6}$/);
    // the shared unit: map units
    m.volumes.unit.set('absolute');
    expect(m.facts(repr).value).not.toContain('σ');
    m.volumes.unit.set('sigma');
    // its eye: the node's
    m.toggleVisible(repr);
    await tick();
    expect(m.visible(repr)!.value).toBe(false);
    // its "…": Remove
    expect(m.hasMenu(repr)).toBe(true);
    expect(m.menu(repr).map((i) => i.id)).toEqual(['core.node.remove']);
  });

  it("a volume's eye is a cascade over its representations, as a component's", async () => {
    const m = make();
    await loadMap();
    await tick();
    const volume = m.rows.value.find((r) => r.kind === 'volume')!;
    const repr = find(m, 'Isosurface');
    const scene = plugin.models.scene;
    expect(m.visible(volume)!.value).toBe(true);
    await plugin.commands.run('scene.set-visibility', { node: repr.id, visible: false });
    await tick();
    // the volume's own cell still draws, its eye reads what is under it
    expect([scene.get(volume.id!)!.visible, m.visible(volume)!.value]).toEqual([true, false]);
    await m.toggleVisible(volume);
    await tick();
    expect([scene.get(volume.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([true, true]);
    await m.toggleVisible(volume);
    await tick();
    expect([scene.get(volume.id!)!.visible, scene.get(repr.id!)!.visible]).toEqual([false, false]);
    expect(m.visible(volume)!.value).toBe(false);
  });

  it("a volume's “…” adds a representation (Isosurface, Direct volume, Slice, Dots): one step each", async () => {
    const m = make();
    await loadMap();
    await tick();
    const volume = find(m, 'blob.ccp4');
    const add = m.menu(volume).find((i) => i.id === 'core.node.add-representation')!;
    expect(submenu(add).map((i) => i.label)).toEqual(['Isosurface', 'Direct volume', 'Slice', 'Dots']);
    const steps = plugin.models.history.steps.value.length;
    submenu(add)
      .find((i) => i.label === 'Slice')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'volume.add-representation', args: { type: 'slice' } });
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(lines(m).filter((l) => l.startsWith('    '))).toEqual(['    Isosurface · 1.50 σ', '    Slice · −0.41 σ']);
    expect(m.icon(find(m, 'Slice')).value).toBe('volume-slice');
  });

  it('a structure with a density map: its Density offered under Other, off; its eye streams (a failure is said, then Retry)', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const structure = m.rows.value[0];
    const other = m.rows.value.find((r) => r.type === 'group' && r.group === 'other')!;
    expect(other).toBeDefined();
    m.setOpen(other, true);
    await tick();
    const density = m.rows.value.find((r) => r.type === 'density')!;
    expect(m.label(density).value).toBe('Density');
    expect(m.facts(density).value).toBe('off');
    expect(m.visible(density)!.value).toBe(false);
    expect(m.menu(density).map((i) => i.label)).toEqual(['Stream density']);
    // the structure menu offers it too
    expect(m.menu(structure).map((i) => i.id)).toContain('core.density.stream');
    // the eye: the fixtures serve no density server, so the stream fails: the row says why and the eye retries
    m.toggleVisible(density);
    await tick();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'volume.set-streaming', args: { structure: structure.id } });
    expect(m.facts(density).value).toMatch(/^failed: /);
    expect(m.menu(density).map((i) => i.label)).toEqual(['Retry']);
    m.toggleVisible(density);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'volume.set-streaming', args: { retry: true } });
    // picked: its key (it has no node while off), unpicked when its structure goes (EC-37)
    m.pick(density);
    expect(m.picked.value).toBe(`density:${structure.id}`);
    await plugin.commands.run('structure.remove', { structure: structure.id });
    await tick();
    expect(m.picked.value).toBeUndefined();
  });
});

describe('a volume loaded alone is cut (F-CLIP-6, viewer › Scene › Tree)', () => {
  it('Clip this… and Slab through this… on its row: the cut on its representations, active (its handles)', async () => {
    await loadMap();
    const m = make();
    await tick();
    const volume = find(m, 'blob.ccp4');
    const ids = m.menu(volume).map((i) => i.id);
    expect(ids).toContain('core.node.clip');
    expect(ids).toContain('core.node.slab');
    const reprs = (await plugin.api.clipping.representations({})).value!.map((r) => r.ref);
    expect(reprs.length).toBeGreaterThan(0);
    for (const place of [undefined, 'slab'] as const) {
      m.action(volume, place ? 'core.node.slab' : 'core.node.clip')!.run!();
      await tick();
      await tick();
      const cut = (await plugin.api.clipping.list()).value!.at(-1)!;
      expect(cut).toMatchObject({ shape: place ? 'cube' : 'plane', representations: reprs });
      expect(plugin.models.tool.value).toMatchObject({ id: 'clip', args: { ref: cut.ref } });
      expect(plugin.models.clipping.active.value).toBe(cut.ref);
      await plugin.api.tool.clear();
    }
    await plugin.api.clipping.clear();
  });
});
