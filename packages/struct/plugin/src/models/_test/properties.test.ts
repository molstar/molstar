/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { PropertyStatus } from '../scene-types.js';
import { cif1cbs } from '../../engine/_test/fixture.js';
import { countingProperty } from './property-fixture.js';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from './scene-fixture.js';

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

const registered: string[] = [];
function register(prop: ReturnType<typeof countingProperty>) {
  p.engine.customStructureProperties.register(prop.provider, false);
  registered.push(prop.provider.descriptor.name);
  return prop;
}
afterEach(() => {
  for (const name of registered.splice(0)) p.engine.customStructureProperties.unregister(name);
});

describe('custom properties: attached on demand, a status per structure (F-SCENE-14)', () => {
  it('goes absent → computing → ready; a second ensure computes nothing', async () => {
    const prop = register(countingProperty('p-ready', { gated: true }));
    const status = p.models.properties.status(one.structure, 'p-ready');
    const seen: PropertyStatus['state'][] = [];
    const off = status.subscribe((s) => seen.push(s.state));
    const done = p.models.properties.ensure(one.structure, 'p-ready');
    expect(status.value.state).toBe('computing');
    prop.open();
    expect(await done).toEqual({ state: 'ready' });
    expect(await p.models.properties.ensure(one.structure, 'p-ready')).toEqual({ state: 'ready' });
    expect(prop.computed()).toBe(1);
    expect(seen).toEqual(['absent', 'computing', 'ready']);
    off.unsubscribe();
  });

  it('a cancel ends what the property reads, at once', async () => {
    let read: AbortSignal | undefined;
    const prop = register(countingProperty('p-reads'));
    vi.spyOn(prop.provider, 'attach').mockImplementation(async (ctx) => {
      await ctx.assetManager.resolve({ url: 'https://slow.example/x' } as never, 'json').run();
    });
    // a server that never answers: only the signal ends the read
    const assets = {
      resolve: (_a: unknown, _t: string, o: { signal: AbortSignal }) => ({
        run: () => {
          read = o.signal;
          return new Promise((_, stop) => o.signal.addEventListener('abort', () => stop(new Error('Aborted'))));
        },
      }),
    };
    const controller = new AbortController();
    const done = p.models.properties.ensure(one.structure, 'p-reads', {
      signal: controller.signal,
      assets: assets as never,
    });
    await vi.waitFor(() => expect(read).toBeDefined());
    controller.abort();
    expect((await done).state).toBe('absent');
  });

  it('a removed consumer cancels the attach: the status is absent again (EC-263)', async () => {
    const prop = register(countingProperty('p-cancel', { gated: true }));
    const controller = new AbortController();
    const done = p.models.properties.ensure(one.structure, 'p-cancel', { signal: controller.signal });
    expect(p.models.properties.status(one.structure, 'p-cancel').value.state).toBe('computing');
    controller.abort();
    expect(p.models.properties.status(one.structure, 'p-cancel').value.state).toBe('absent');
    prop.open();
    expect((await done).state).toBe('absent');
    await p.settle();
    expect(p.models.properties.status(one.structure, 'p-cancel').value.state).toBe('absent');
  });

  it('a failure leaves its issue; a property that does not apply, or none, fails with its code (EC-262)', async () => {
    register(countingProperty('p-fails', { fails: true }));
    const failed = await p.models.properties.ensure(one.structure, 'p-fails');
    expect(failed).toMatchObject({
      state: 'failed',
      issue: { code: 'struct.properties.failed', source: one.structure },
    });
    expect(failed.state === 'failed' && failed.issue.message).toContain('the service is down');
    register(countingProperty('p-never', { applies: () => false }));
    expect(await p.models.properties.ensure(one.structure, 'p-never')).toMatchObject({
      issue: { code: 'struct.properties.not-applicable' },
    });
    expect(await p.models.properties.ensure(one.structure, 'p-none')).toMatchObject({
      issue: { code: 'struct.properties.unknown' },
    });
    expect(await p.models.properties.ensure('nope', 'p-fails')).toMatchObject({
      issue: { code: 'struct.properties.no-structure' },
    });
  });

  it('a switch drops it and attaches it again for the new structure; a removed structure drops it', async () => {
    const prop = register(countingProperty('p-switch'));
    await p.models.properties.ensure(one.structure, 'p-switch');
    expect(prop.computed()).toBe(1);
    await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
    await p.settle();
    expect(prop.computed()).toBe(2);
    expect(p.models.properties.status(one.structure, 'p-switch').value.state).toBe('ready');

    const two = await load1cbs(p.engine, 'again');
    await p.models.properties.ensure(two.structure, 'p-switch');
    await p.run('structure.remove', { structure: two.structure });
    expect(p.models.properties.status(two.structure, 'p-switch').value.state).toBe('absent');
  });

  it('`scene.behavior.properties-on-load` attaches its properties to each structure a load made; an undo never re-runs them', async () => {
    const q = await sceneTestPlugin();
    await q.plugin.behaviors.update('scene.behavior.properties-on-load', { properties: ['p-auto'] });
    await q.plugin.behaviors.setEnabled('scene.behavior.properties-on-load', true);
    const prop = countingProperty('p-auto');
    q.engine.customStructureProperties.register(prop.provider, false);
    try {
      // a structure the engine makes outside a load is not a load's
      await load1cbs(q.engine, 'by the engine');
      await q.settle();
      expect(prop.computed()).toBe(0);
      const r = await q.run<{ structures: string[] }>('data.load-data', { data: cif1cbs(), format: 'mmcif' });
      const loaded = { structure: r.data!.structures[0] };
      await q.settle();
      expect(q.models.properties.status(loaded.structure, 'p-auto').value.state).toBe('ready');
      expect(prop.computed()).toBe(1);
      // a structure that comes back (a removal undone, then redone and undone again) is not new: no run, redo kept
      const steps = q.models.history.steps.value.length;
      await q.run('structure.remove', { structure: loaded.structure });
      await q.run('history.undo');
      await q.settle();
      expect(q.models.history.canRedo.value).toBe(true);
      await q.run('history.redo');
      await q.run('history.undo');
      await q.settle();
      expect(prop.computed()).toBe(1);
      expect(q.models.history.steps.value.length).toBe(steps);
      expect(q.models.history.canRedo.value).toBe(true);
      // the load itself undone and redone: what comes back is no load (no `loaded`), nothing runs
      await q.run('history.undo');
      await q.run('history.undo');
      await q.run('history.redo');
      await q.settle();
      expect(prop.computed()).toBe(1);
    } finally {
      q.dispose();
    }
  });
});
