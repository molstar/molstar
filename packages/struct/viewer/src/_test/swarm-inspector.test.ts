/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { entitiesCif, framesSimularium, picksStar } from '@molstar/struct-plugin/testing';
import {
  ParticleCellInspector,
  ParticleListInspector,
  listFactRows,
  targetLineText,
} from '../views/particles/particle-inspector.js';
import { type NodeInspector, SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { defaultPlugin } from './fixture.js';

// A particle list's inspector (viewer › Particles › Inspector), headless over a real plugin, on lists made in code
// (200 picks, a 30-sphere trajectory): its facts, its targets (source, state, the picked one's field: a PDB id, a URL
// or a file; a failed one with why, EC-373), its source, playback forms; a representation's inspector (the types its
// list can have, the particle themes, by path); each edit one undo step. Named apart from the particle suites.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let list: ParticleListInspector | undefined;
let nodes: SceneInspectorModel | undefined;
const picked = new State<string | undefined>(undefined);
let ran: { id: string; args: Record<string, unknown> }[] = [];
afterEach(async () => {
  list?.dispose();
  nodes?.dispose();
  list = nodes = undefined;
  picked.set(undefined);
  ran = [];
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}, options?: { gesture?: string }) => {
  ran.push({ id, args: args as Record<string, unknown> });
  return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
    origin: 'person',
    ...options,
  });
};
const steps = () => plugin.models.history.steps.value.length;
const enc = new TextEncoder();

async function load(name: string, text: string) {
  const r = await plugin.api.data.loadFiles({ files: [{ name, bytes: enc.encode(text) }] }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  return r.value!.made.find((m) => m.kind === 'particles')!.ref;
}

async function settled() {
  await plugin.settle();
  for (let k = 0; k < 3; k++) {
    await list?.reading;
    await nodes?.reading;
    await plugin.settle();
  }
}

describe("a list's inspector", () => {
  it('its facts as plain rows; its one target, from the file; the source form; one step a target from a PDB id', async () => {
    const ref = await load('picks.star', picksStar(200));
    list = new ParticleListInspector({ plugin, run }, ref);
    await settled();
    const facts = Object.fromEntries(list.facts.value.map((f) => [f.label, f.value]));
    expect(facts).toMatchObject({ Particles: '200', Format: 'RELION STAR', Orientations: 'yes' });
    // a kind it has none of is left out: no "Fibers: none", no "Entities: none"
    expect(Object.keys(facts)).not.toEqual(expect.arrayContaining(['Fibers']));
    expect(facts.Entities).toBeUndefined();
    expect(facts.Compartments).toBeUndefined();
    expect(Object.values(facts)).not.toContain('none');
    // picks have no cell: no Cell fact
    expect(facts.Cell).toBeUndefined();
    expect(list.targets.value).toHaveLength(1);
    expect(list.picked.value).toMatchObject({ id: 0, state: 'none', source: { kind: 'format' } });
    expect(list.text.value).toBe('');
    expect(list.source.value?.params).toHaveProperty('particleRadius');
    expect(list.playback.value).toBeUndefined();
    expect(list.tiles.value).toBeUndefined();
    // a source form edit: the list read again, one step
    const before = steps();
    list.source.value!.setAt('particleRadius', 40);
    await settled();
    expect(steps()).toBe(before + 1);
    expect(ran.at(-1)).toEqual({ id: 'particles.set-source', args: { ref, params: { particleRadius: 40 } } });
    // a URL that is not read: failed, its why; the field keeps the URL
    list.text.set('fixture:gone.cif');
    await list.setSource();
    await settled();
    expect(ran.at(-1)).toEqual({
      id: 'particles.set-targets',
      args: { ref, targets: [{ target: 0, source: { url: 'fixture:gone.cif' } }] },
    });
    expect(list.picked.value).toMatchObject({ state: 'failed', source: { kind: 'url' } });
    expect(list.picked.value?.error?.message).toMatch(/not read from fixture:/);
    // its line says why, not "failed"
    expect(targetLineText(list.picked.value!)).toBe('Not read from fixture:gone.cif');
    expect(list.text.value).toBe('fixture:gone.cif');
    // a file: read, one step; back to the file's own
    const at = steps();
    const file = { name: 'p450.cif', arrayBuffer: async () => enc.encode(entitiesCif()).buffer as ArrayBuffer };
    await list.openFile(file);
    await settled();
    expect(steps()).toBe(at + 1);
    expect(list.picked.value).toMatchObject({ state: 'ok', source: { kind: 'file', label: 'p450.cif' } });
    await list.reset();
    await settled();
    expect(list.picked.value).toMatchObject({ state: 'none', source: { kind: 'format' } });
    await plugin.commands.run('history.undo');
    await settled();
    expect(list.picked.value).toMatchObject({ state: 'ok', source: { kind: 'file' } });
  });

  it('a PDB id in the field is a PDB source; a list with frames has its playback form', async () => {
    const ref = await load('actin.simularium', framesSimularium(30, 4));
    list = new ParticleListInspector({ plugin, run }, ref);
    await settled();
    expect(listFactRows(list.info.value!).find((f) => f.label === 'Entities')?.value).toBe('3');
    expect(list.playback.value?.values.value).toEqual({ mode: 'loop', secondsPerPass: 5 });
    list.playback.value!.setAt('mode', 'palindrome');
    await settled();
    expect(ran.at(-1)).toEqual({ id: 'particles.set-options', args: { ref, mode: 'palindrome' } });
    // three targets (agent types): the first picked, another picked by a click
    expect(list.targets.value.map((t) => t.name)).toEqual(['actin', 'myosin', 'tropomyosin']);
    list.pick(2);
    list.text.set('4v4q');
    void list.setSource();
    expect(ran.at(-1)).toEqual({
      id: 'particles.set-targets',
      args: { ref, targets: [{ target: 2, source: { pdb: '4V4Q' } }] },
    });
  });
});

describe("a particle representation's inspector", () => {
  it('titled by its list; the types its list can have (Fibers greyed with why); the particle themes; by path', async () => {
    const ref = await load('picks.star', picksStar(200));
    const repr = plugin.models.particles.value.find((l) => l.ref === ref)!.representations[0];
    nodes = new SceneInspectorModel({ plugin, run }, picked);
    picked.set(repr);
    await settled();
    const i = nodes.current.value as NodeInspector;
    expect(i.kind).toBe('Particle representation');
    expect(i.type.value).toBe('spacefill');
    expect(i.types.map((t) => [t.value, t.disabled])).toEqual([
      ['spacefill', undefined],
      ['orientation', undefined],
      ['fibers', 'No fibers in this list'],
      ['target', 'Set its target first'],
    ]);
    await new Promise((r) => setTimeout(r, 0));
    // the common particle themes the list's representation lists (picks have no entities: no Entity)
    expect(i.swatches.value.map((s) => s.value).sort()).toEqual(['particle-index', 'uniform']);
    const before = steps();
    i.setTheme('uniform');
    await settled();
    expect(steps()).toBe(before + 1);
    expect(ran.at(-1)).toMatchObject({
      id: 'particles.set-representation',
      args: { ref: repr, path: 'colorTheme.name' },
    });
    expect(i.theme.value).toBe('uniform');
    i.setType('orientation');
    await settled();
    expect(i.type.value).toBe('orientation');
    expect(i.theme.value).toBe('uniform');
  });

  it("a unit cell's inspector: its kind; its params read (color, opacity)", async () => {
    const ref = await load('actin.simularium', framesSimularium(30, 4));
    const cell = plugin.models.scene.children(ref).value.find((n) => n.kind === 'particles-cell')!;
    nodes = new SceneInspectorModel({ plugin, run }, picked);
    picked.set(cell.id);
    await settled();
    const i = nodes.current.value as NodeInspector;
    expect(i.kind).toBe('Unit cell');
    expect(i.values.value).toHaveProperty('cellColor');
    const before = steps();
    await run('particles.set-unit-cell', { ref, opacity: 0.5 });
    await settled();
    expect(steps()).toBe(before + 1);
    expect(i.values.value?.alpha).toBe(0.5);
    // a drag of the cell's opacity: one transaction, one step
    const form = new ParticleCellInspector({ plugin, run }, ref, { color: 0xffa500, opacity: 0.5 });
    const at = steps();
    form.form.begin('opacity');
    form.form.setAt('opacity', 40);
    await settled();
    form.form.setAt('opacity', 30);
    await settled();
    form.form.commit('opacity');
    await plugin.commands.transactions.idle();
    await settled();
    expect(ran.filter((r) => r.id === 'particles.set-unit-cell').length).toBeGreaterThanOrEqual(2);
    expect(steps()).toBe(at + 1);
    expect(i.values.value?.alpha).toBe(0.3);
  });

  it("a drag in a list's source form is one step", async () => {
    const ref = await load('picks.star', picksStar(200));
    list = new ParticleListInspector({ plugin, run }, ref);
    await settled();
    const before = steps();
    list.source.value!.begin('particleRadius');
    list.source.value!.setAt('particleRadius', 30);
    await settled();
    list.source.value!.setAt('particleRadius', 35);
    await settled();
    list.source.value!.commit('particleRadius');
    await plugin.commands.transactions.idle();
    await settled();
    expect(steps()).toBe(before + 1);
  });
});
