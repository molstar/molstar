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
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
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
    await new Promise((r) => setTimeout(r, 5));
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
    const tx = plugin.commands.transactions.begin<unknown>({
      key: `cell:${repr.id}/type.params.alpha`,
      read: { value: before.type.params.alpha } as never,
      send: () => new Promise(() => {}),
      live: false,
    });
    tx.update(0.25);
    const composed = (await commands().run('scene.read-node', { node: repr.id })).value.params;
    const committed = (await commands().run('scene.read-node', { node: repr.id, committed: true })).value.params;
    expect(composed.type.params.alpha).toBe(0.25);
    expect(committed.type.params.alpha).toBe(before.type.params.alpha);
    expect(composed.colorTheme).toBe(committed.colorTheme);
    await tx.cancel();
  });
});
