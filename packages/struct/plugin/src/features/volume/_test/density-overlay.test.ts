/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The overlay (plugin › Models › Overlay): `models.density` is committed ⊕ pending, so a reader that never heard of
// transactions sees a channel's drag in the flush it is made, a rollback in one flush, and a settle to the dragged
// value not at all; `committed` and a saved session never hold a value half dragged. A node's eye the same, through
// `models.scene` and `scene.read-node`.

import { readFileSync } from 'node:fs';
import { derive } from '@molstar/core/reactive';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { cellKey } from '../../../models/scene.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { densityServerCif, recordingAssets, testStructPlugin } from '../../../testing.js';
import { densityHeader } from './fixtures.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);
const recorded = recordingAssets((url) => {
  if (url === 'fixture:ds/x-ray/1cbs') return JSON.stringify(densityHeader());
  if (url.startsWith('fixture:ds/x-ray/1cbs/')) return densityServerCif({ n: 5 });
  return undefined;
});

let plugin: StructPluginInternals;
let structure: string;
type Run = { run(id: string, a: object, o?: object): Promise<{ ok: boolean; value?: any; message?: string }> };
const commands = () => plugin.commands as unknown as Run;
beforeAll(async () => {
  plugin = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { volume: { streaming: { server: 'fixture:ds' } } },
    assets: recorded,
  })) as StructPluginInternals;
  const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  structure = r.value!.structures[0];
  await commands().run('volume.set-streaming', { structure }, { origin: 'person' });
  await plugin.settle();
  await commands().run('volume.get-streaming', { structure });
});
afterAll(async () => {
  await plugin?.dispose();
});

const opacityIn = (m: ReadonlyMap<string, { channels: readonly { name: string; opacity: number }[] }>) =>
  m.get(structure)?.channels.find((c) => c.name === '2fo-fc')?.opacity;

describe('models.density, committed ⊕ pending', () => {
  it('a second reader sees each dragged value, the commit is one step, a settle to the dragged value tells nothing', async () => {
    const density = plugin.models.density;
    const start = opacityIn(density.state.value)!;
    // a reader of one channel's opacity (Scene's channel row reads its level so)
    const seen: (number | undefined)[] = [];
    const stop = derive(density.state, opacityIn).listen((v) => seen.push(v));
    const steps = plugin.models.history.steps.value.length;
    const tx = density.edit(structure, '2fo-fc', 'opacity');
    const values = [0.31, 0.42, 0.53, 0.64];
    for (const v of values) tx.update(v);
    // each value in the flush it was set, before any engine run ended
    expect(seen).toEqual(values);
    expect(density.committed(structure)?.channels.find((c) => c.name === '2fo-fc')?.opacity).toBe(start);
    const out = await tx.commit();
    await plugin.settle();
    expect(out).toEqual({ ok: true });
    expect(seen).toEqual(values);
    expect(opacityIn(density.state.value)).toBe(0.64);
    expect(density.committed(structure)?.channels.find((c) => c.name === '2fo-fc')?.opacity).toBe(0.64);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // the read command returns the same composed value
    const read = await commands().run('volume.get-streaming', { structure });
    expect(read.value.channels.find((c: { name: string }) => c.name === '2fo-fc').opacity).toBe(0.64);
    stop();
  });

  it('a refused send rolls back in one flush for every reader', async () => {
    const density = plugin.models.density;
    const start = opacityIn(density.state.value)!;
    const seen: (number | undefined)[] = [];
    const stop = derive(density.state, opacityIn).listen((v) => seen.push(v));
    // a stand-in for the engine's refusal: the structure's ref is wrong for the send
    const tx = plugin.commands.transactions.begin<unknown>({
      key: `density:${structure}/2fo-fc/opacity`,
      read: plugin.models.density.stream(structure) as never,
      send: async () => ({ ok: false, message: 'Refused.' }),
    });
    tx.update(0.9);
    expect(seen).toEqual([0.9]);
    await plugin.commands.transactions.idle();
    expect(seen).toEqual([0.9, start]);
    expect(tx.phase).toBe('failed');
    stop();
  });

  it('a saved session waits for the open drag and holds no dragged value', async () => {
    const density = plugin.models.density;
    const tx = density.edit(structure, '2fo-fc', 'level');
    tx.update(2.5);
    let saved = false;
    const save = commands()
      .run('session.save', { form: 'tree' })
      .then((r) => {
        saved = true;
        return r;
      });
    await new Promise((r) => setTimeout(r, 0)); // a negative has no condition: one turn runs what was queued
    expect(saved).toBe(false);
    await tx.commit();
    const r = await save;
    expect(r.ok).toBe(true);
    expect(density.committed(structure)?.channels.find((c) => c.name === '2fo-fc')?.level).toBe(2.5);
  });
});

describe('models.scene and scene.read-node, committed ⊕ pending', () => {
  it('an eye’s transaction is every node reader’s `visible` at once; committed stays the engine’s', async () => {
    const scene = plugin.models.scene;
    const node = scene.children(structure, 'components').value[0];
    const seen: boolean[] = [];
    const stop = scene.node(node.id).listen((n) => n && seen.push(n.visible));
    const tx = scene.edit(node.id, 'visible', commands as never);
    tx.update(false);
    expect(seen).toEqual([false]);
    expect(scene.committed(node.id)?.visible).toBe(true);
    await tx.commit();
    await plugin.settle();
    expect(scene.get(node.id)?.visible).toBe(false);
    expect(scene.committed(node.id)?.visible).toBe(false);
    expect(seen).toEqual([false]);
    // Undo: no transaction open, the nodes follow the engine
    await commands().run('history.undo', {});
    await plugin.settle();
    expect(scene.get(node.id)?.visible).toBe(true);
    stop();
  });

  it('scene.read-node returns a param path’s optimistic value; `committed` the engine’s', async () => {
    const scene = plugin.models.scene;
    const repr = scene.children(scene.children(structure, 'components').value[0].id).value[0];
    const before = (await commands().run('scene.read-node', { node: repr.id })).value.params;
    // the key a form makes of its path (`type:<name>/alpha`): the one `composeCell` reads
    const def = (await commands().run('scene.read-node', { node: repr.id })).value.definition;
    const path = `type:${before.type.name}/alpha`;
    const form = new ParamsFormModel(def, before, {
      transactions: {
        begin: (p) =>
          plugin.commands.transactions.begin<unknown>({
            key: cellKey(repr.id, p),
            read: { value: undefined } as never,
            send: () => new Promise(() => {}),
            live: false,
          }),
      },
    });
    form.begin(path);
    form.setAt(path, 0.25);
    const composed = (await commands().run('scene.read-node', { node: repr.id })).value.params;
    const committed = (await commands().run('scene.read-node', { node: repr.id, committed: true })).value.params;
    expect(composed.type.params.alpha).toBe(0.25);
    expect(committed.type.params.alpha).toBe(before.type.params.alpha);
    expect(composed.colorTheme).toBe(committed.colorTheme);
    form.cancel(path);
    await plugin.commands.transactions.idle();
  });
});

describe('the other read models, committed ⊕ pending', () => {
  /** A read model's one value followed by a second reader: each change it is told. */
  const follow = <T, V>(state: { value: T; listen(fn: (v: T) => void): () => void }, pick: (v: T) => V) => {
    const seen: V[] = [];
    const stop = derive(state as never, pick).listen((v: V) => seen.push(v));
    return { seen, stop };
  };

  it('the canvas look: an item dragged shows in the look at once, the engine draws the committed one, one step', async () => {
    const canvas = plugin.models.canvas;
    const before = canvas.committedLook().value.background.color;
    const { seen, stop } = follow(canvas.look(), (l) => l.background.color);
    const steps = plugin.models.history.steps.value.length;
    const tx = canvas.edit(undefined, 'background.color');
    tx.update(0x112233);
    tx.update(0x223344);
    expect(seen.slice(0, 2)).toEqual([0x112233, 0x223344]);
    expect(await tx.commit()).toEqual({ ok: true });
    await plugin.settle();
    expect(canvas.committedLook().value.background.color).toBe(0x223344);
    expect(seen.at(-1)).toBe(0x223344);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(before).not.toBe(0x223344);
    stop();
  });

  it('a style layer’s value: every reader of the layers sees it, committed stays the engine’s until the commit', async () => {
    await commands().run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5 });
    await plugin.settle();
    const looks = plugin.models.looks;
    const layer = looks.layers(structure).value.find((l) => l.kind === 'transparency')!;
    const { seen, stop } = follow(looks.layers(structure), (ls) => ls.find((l) => l.ref === layer.ref)?.value);
    const tx = looks.editLayer(layer.ref);
    tx.update(0.25);
    expect(seen).toEqual([0.25]);
    expect(looks.committedLayers(structure).value.find((l) => l.ref === layer.ref)?.value).toBe(0.5);
    // the layer as overlaid keeps its own words
    expect(looks.layers(structure).value.find((l) => l.ref === layer.ref)?.where).toBeTruthy();
    await tx.commit();
    await plugin.settle();
    expect(looks.committedLayers(structure).value.find((l) => l.ref === layer.ref)?.value).toBe(0.25);
    stop();
  });

  it('models.clipping.cuts: a cut flipped in the flush it is set, clipping.list returns it; an empty choice refused at the end', async () => {
    const add = await commands().run('clipping.add', { target: 'polymer' });
    expect(add.ok).toBe(true);
    const ref = add.value.ref as string;
    const clipping = plugin.models.clipping;
    const start = (await commands().run('clipping.list', {})).value.find((c: { ref: string }) => c.ref === ref);
    const { seen, stop } = follow(clipping.cuts, (cs) => cs.find((c) => c.ref === ref)?.invert);
    const tx = clipping.edit(ref, 'invert');
    tx.update(!start.invert);
    expect(seen).toEqual([!start.invert]);
    const listed = (await commands().run('clipping.list', {})).value.find((c: { ref: string }) => c.ref === ref);
    expect(listed.invert).toBe(!start.invert);
    expect(clipping.committed().find((c) => c.ref === ref)?.invert).toBe(start.invert);
    await tx.commit();
    await plugin.settle();
    expect(clipping.committed().find((c) => c.ref === ref)?.invert).toBe(!start.invert);

    const choice = clipping.edit(ref, 'representations');
    choice.update([]);
    expect(clipping.cuts.value.find((c) => c.ref === ref)?.representations).toEqual([]);
    const out = await choice.commit();
    expect(out.ok).toBe(false);
    expect(clipping.cuts.value.find((c) => c.ref === ref)?.representations).toEqual(start.representations);
    stop();
    await commands().run('clipping.remove', { ref });
  });

  it('models.move.poses: a pose dragged shows at once, move.list returns it, one step at its commit', async () => {
    // a plugin of its own: a moved structure's region is fetched again for where it is now, which the density tests
    // (their channels' values) share
    const own = (await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
    })) as StructPluginInternals;
    try {
      const run = own.commands as unknown as Run;
      const r = await own.api.data.loadData(
        { data: readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8'), format: 'mmcif' },
        { origin: 'host' },
      );
      const s = r.value!.structures[0];
      const list = await run.run('move.list', {});
      const model = list.value.find((m: { ref: string }) => m.ref === s);
      const move = own.models.move;
      const { seen, stop } = follow(move.poses, (ps) => ps.find((p) => p.ref === s)?.pose.position[0]);
      const steps = own.models.history.steps.value.length;
      const tx = move.edit(s);
      const x = model.pose.position[0] + 5;
      tx.update({ ...model.pose, position: [x, model.pose.position[1], model.pose.position[2]] });
      expect(seen).toEqual([x]);
      expect((await run.run('move.list', {})).value.find((m: { ref: string }) => m.ref === s).pose.position[0]).toBe(x);
      expect(move.committed().find((m) => m.ref === s)?.pose.position[0]).toBeCloseTo(model.pose.position[0], 5);
      await tx.commit();
      await own.settle();
      expect(move.committed().find((m) => m.ref === s)?.pose.position[0]).toBeCloseTo(x, 4);
      expect(own.models.history.steps.value.length).toBe(steps + 1);
      stop();
    } finally {
      await own.dispose();
    }
  });
});

describe('a moved structure keeps its streamed density (plugin › Tools › Move, Streaming)', () => {
  it('moved (its conformation transform inserted), moved back, streamed again: the channels read every time', async () => {
    const own = (await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { volume: { streaming: { server: 'fixture:ds' } } },
      assets: recorded,
    })) as StructPluginInternals;
    try {
      const run = own.commands as unknown as Run;
      const r = await own.api.data.loadData(
        { data: readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8'), format: 'mmcif' },
        { origin: 'host' },
      );
      const s = r.value!.structures[0];
      await run.run('volume.set-streaming', { structure: s }, { origin: 'person' });
      await own.settle();
      const channels = async () =>
        ((await run.run('volume.get-streaming', { structure: s })).value?.channels ?? []).map(
          (c: { name: string }) => c.name,
        );
      const names = await channels();
      expect(names.length).toBeGreaterThan(0);
      const pose = (await run.run('move.list', {})).value.find((m: { ref: string }) => m.ref === s).pose;
      const moved = await run.run('move.set', { ref: s, position: [pose.position[0] + 5, ...pose.position.slice(1)] });
      expect(moved.ok, moved.message).toBe(true);
      await own.settle();
      expect(await channels()).toEqual(names);
      expect(own.models.density.state.value.get(s)?.channels.map((c) => c.name)).toEqual(names);
      await run.run('move.set', { ref: s, position: pose.position });
      await own.settle();
      expect(await channels()).toEqual(names);
      // on again: the same stream (not a second one beside it)
      expect((await run.run('volume.set-streaming', { structure: s }, { origin: 'person' })).ok).toBe(true);
      await own.settle();
      expect(await channels()).toEqual(names);
    } finally {
      await own.dispose();
    }
  });
});

describe('what decides on the engine reads committed, never a value being dragged', () => {
  /** An open edit that is shown, never sent (a drag still under the pointer). */
  const pending = (key: string, value: unknown) => {
    const tx = plugin.commands.transactions.begin<unknown>({
      key,
      read: { value: undefined } as never,
      send: () => new Promise(() => {}),
      live: false,
    });
    tx.update(value);
    return tx;
  };

  it('a hide decides on the engine’s layers: hiding again while its layer is dragged changes nothing', async () => {
    const before = new Set(plugin.models.looks.committedLayers(structure).value.map((l) => l.ref));
    expect((await commands().run('representation.hide', { target: 'ligand' })).ok).toBe(true);
    const layer = plugin.models.looks.committedLayers(structure).value.find((l) => !before.has(l.ref))!;
    const tx = pending(`layer:${layer.ref}`, 0.3);
    const again = await commands().run('representation.hide', { target: 'ligand' });
    expect((again as unknown as { result?: { changed?: boolean } }).result?.changed).toBe(false);
    await tx.cancel();
    await commands().run('representation.show', { target: 'ligand' });
  });

  it('the clipping settings report the engine’s look while its ghost is dragged', async () => {
    const ghost = plugin.models.canvas.committedLook().value.clipping.ghost as { params?: { alpha?: number } };
    const before = (await commands().run('clipping.get-settings', {})).value.ghostOpacity;
    const tx = pending('look:main/clipping.ghost', { ...ghost, params: { ...(ghost.params ?? {}), alpha: 0.987 } });
    expect(plugin.models.canvas.look().value.clipping.ghost).not.toBe(ghost);
    expect((await commands().run('clipping.get-settings', {})).value.ghostOpacity).toBe(before);
    await tx.cancel();
  });
});

describe('an entity hidden: Undo and a session (plugin › Scene › Visibility)', () => {
  // none hidden reads as no list or an empty one (a show after a hide leaves the empty list)
  const hiddenParts = () => plugin.host.engine.state.data.cells.get(structure)!.state.hiddenParts ?? [];
  const ligandEntity = async () =>
    (await commands().run('contents.get', { structure })).value.entities.find(
      (e: { kind: string }) => e.kind === 'non-polymer',
    ) as { id: string; visible: boolean };

  it('Undo of a hide shows it again; Redo hides it again', async () => {
    const e = await ligandEntity();
    await commands().run('contents.set-visibility', { structure, target: `@${e.id}`, visible: false });
    expect(hiddenParts()).toHaveLength(1);
    await commands().run('history.undo', {});
    await plugin.settle();
    expect(hiddenParts()).toHaveLength(0);
    expect((await ligandEntity()).visible).toBe(true);
    await commands().run('history.redo', {});
    await plugin.settle();
    expect(hiddenParts()).toHaveLength(1);
    expect((await ligandEntity()).visible).toBe(false);
    await commands().run('contents.set-visibility', { structure, target: `@${e.id}`, visible: true });
  });

  it('a hide in words; the emptied ligand’s representation keeps its name; no Entities row goes loading', async () => {
    const scene = plugin.models.scene;
    const e = await ligandEntity();
    // the Entities rows read (made), and the ligand's representation named by its object
    const rows = scene.children(structure, 'entities');
    await vi.waitFor(
      () => {
        if (scene.group(structure, 'entities').value.state !== 'ready') throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    const ligand = scene.children(structure, 'components').value.find((c) => c.label === 'Ligand')!;
    const repr = scene.children(ligand.id).value[0];
    const name = repr.label;
    const groups: string[] = [];
    const stop = scene.group(structure, 'entities').listen((g) => groups.push(g.state));
    await commands().run('contents.set-visibility', { structure, target: `@${e.id}`, visible: false });
    await plugin.settle();
    expect(scene.get(repr.id)?.label).toBe(name);
    expect(groups).not.toContain('pending');
    expect(rows.value.find((r) => r.id === e.id)?.visible).toBe(false);
    const step = plugin.models.history.steps.value[0];
    expect(step.label).toMatch(/^Hide /);
    expect(step.label).not.toContain('@');
    expect(step.label).not.toContain('/entities/');
    await commands().run('contents.set-visibility', { structure, target: `@${e.id}`, visible: true });
    await plugin.settle();
    expect(plugin.models.history.steps.value[0].label).toMatch(/^Show /);
    expect(groups).not.toContain('pending');
    stop();
  });

  it('a saved session keeps what is hidden, and opens with it hidden', async () => {
    // a plugin of its own: opening the session replaces the tree the other tests share (shuffled, they would follow it)
    const own = (await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
    })) as StructPluginInternals;
    try {
      const run = own.commands as unknown as Run;
      const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
      const r = await own.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
      let s = r.value!.structures[0];
      const hidden = () => own.host.engine.state.data.cells.get(s)!.state.hiddenParts;
      const ligand = async () =>
        (await run.run('contents.get', { structure: s })).value.entities.find(
          (e: { kind: string }) => e.kind === 'non-polymer',
        ) as { id: string; visible: boolean };
      const e = await ligand();
      await run.run('contents.set-visibility', { structure: s, target: `@${e.id}`, visible: false });
      // an archive: the data travels with the tree
      const saved = await run.run('session.save', {});
      expect(saved.ok).toBe(true);
      await run.run('contents.set-visibility', { structure: s, target: `@${e.id}`, visible: true });
      expect(hidden() ?? []).toHaveLength(0);
      const opened = await run.run('session.open', {
        file: { name: saved.value.name, bytes: saved.value.bytes },
        confirm: true,
      });
      expect(opened.ok).toBe(true);
      await own.settle();
      s = own.models.scene.roots.value[0].id;
      expect(hidden()).toHaveLength(1);
      expect((await ligand()).visible).toBe(false);
    } finally {
      await own.dispose();
    }
  });
});

describe('a structure removed: its per-structure entries go with it', () => {
  it('density’s committed streaming and the layers’ states are pruned at the structure’s removal', async () => {
    const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const other = r.value!.structures[0];
    await commands().run('volume.set-streaming', { structure: other }, { origin: 'person' });
    await plugin.settle();
    await commands().run('volume.get-streaming', { structure: other });
    const density = plugin.models.density;
    expect(density.committed(other)).toBeDefined();
    const looks = plugin.models.looks;
    const layers = looks.layers(other);
    const committed = looks.committedLayers(other);
    expect(looks.layers(other)).toBe(layers);
    expect((await commands().run('structure.remove', { structure: other })).ok).toBe(true);
    await plugin.settle();
    expect(density.committed(other)).toBeUndefined();
    expect(density.state.value.has(other)).toBe(false);
    // the states held for it are let go: a read of the ref now makes new ones
    expect(looks.layers(other)).not.toBe(layers);
    expect(looks.committedLayers(other)).not.toBe(committed);
    // the other structure's are kept
    expect(density.committed(structure)).toBeDefined();
  });
});
