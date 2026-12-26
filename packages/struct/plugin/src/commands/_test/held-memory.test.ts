/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';
import type { Structure } from '@molstar/model/structure';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { beforeEach, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import type { StructTargetReader } from '../../selection/reader.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testSecurityDefaults } from '../../security/policy.js';
import { testStructPlugin } from '../../testing.js';
import { Entries, serve, server } from '../../load/_test/held-server.js';

// What is out of the scene and out of history is held by nothing (plugin › History, Bounds; plugin › Targets).

beforeEach(serve);

const collect = async () => {
  setFlagsFromString('--expose-gc');
  const gc: () => void = runInNewContext('gc');
  for (let i = 0; i < 5; i++) {
    await new Promise((r) => setTimeout(r, 5));
    gc();
  }
};
const make = async (): Promise<StructPluginInternals> => {
  server.open = true;
  return (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { ...Entries, history: { limit: 2 }, security: { test: testSecurityDefaults({ hosts: ['a.test'] }) } },
    assets: () => ({ manager: new DefaultAssetManager() }),
  })) as StructPluginInternals;
};
const run = async (p: StructPluginInternals, id: string, args: object = {}) => {
  const r = await p.commands.run(id as 'history.undo', args as never);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
};
/** A structure loaded, targets read in it, and it let go of: what is left of it. */
async function shown(p: StructPluginInternals): Promise<WeakRef<Structure>[]> {
  await run(p, 'data.load-entry', { ids: '1cbs' });
  for (const t of ['polymer', 'ligand', 'A:1-10']) p.targets.resolve(t);
  return p.models.scene.roots.value.map((n) => new WeakRef(p.host.engine.state.data.cells.get(n.id)!.obj!.data));
}

it('a structure cleared and past history, and its resolved targets', async () => {
  const p = await make();
  const targets = p.targets as unknown as StructTargetReader;
  const gone: WeakRef<Structure>[] = [];
  for (let i = 0; i < 3; i++) {
    gone.push(...(await shown(p)));
    await run(p, 'session.clear', { confirm: true });
  }
  expect(targets.cached).toBeGreaterThan(0);
  for (let i = 0; i < 4; i++) await run(p, 'camera.save-view', { name: `${i}` });
  await collect();
  expect(gone).toHaveLength(3);
  expect(gone.filter((r) => r.deref())).toHaveLength(0);
  expect(targets.cached).toBe(0);
  await p.dispose();
});

it('a disposed plugin: its structures, its files, itself', async () => {
  const left: WeakRef<object>[] = [];
  await (async () => {
    const p = await make();
    left.push(...(await shown(p)), new WeakRef(p), new WeakRef(p.host.engine));
    for (const { file } of p.host.engine.managers.asset.assets) left.push(new WeakRef(file));
    await run(p, 'session.clear', { confirm: true });
    await run(p, 'history.undo');
    left.push(...p.models.history.checkpoints.redo.map((c) => new WeakRef(c as object)));
    await p.dispose();
  })();
  await collect();
  expect(left.map((r) => r.deref()?.constructor.name).filter(Boolean)).toEqual([]);
});
