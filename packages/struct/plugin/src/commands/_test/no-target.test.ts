/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A target a page passes as `undefined` (`{ target: e.at }` of a click on nothing) is no target, never the command's
// own default (plugin › Commands › Runner, No target).

import { afterAll, beforeAll, expect, it } from 'vitest';
import { Clipping } from '../../features/clipping/index.js';
import { Selection } from '../../features/selection/index.js';
import { Tools } from '../../features/tools/index.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection, Tools, Clipping] });
  await load1cbs(p.engine);
  await p.settle();
});
afterAll(() => p.dispose());

const None = { ok: false, code: 'invalid', field: 'target', detail: { code: 'struct.target.undefined' } };
const run = (id: string, args: object) => p.plugin.commands.run(id as never, args as never) as Promise<any>;
const cuts = async () => (await run('clipping.list', {})).value.length;

it('is refused, and told', async () => {
  const r = await run('clipping.add', { target: undefined, place: 'slab' });
  expect(r).toMatchObject(None);
  expect(r.message).toMatch(/nothing/);
  expect(await cuts()).toBe(0);
  expect(p.models.log.entries.value.some((e) => e.code === 'struct.target.undefined')).toBe(true);
});

it('is refused in a group too', async () => {
  await p.plugin.commands.group('Cut', async (g) => {
    expect(await g.run('clipping.add' as never, { target: undefined } as never)).toMatchObject(None);
  });
  expect(await cuts()).toBe(0);
});

it('left out, it keeps its meaning', async () => {
  expect(await run('clipping.add', { place: 'slab' })).toMatchObject({ ok: true });
  expect(await cuts()).toBe(1);
});
