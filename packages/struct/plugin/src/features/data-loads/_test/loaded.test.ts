/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import type { StructBehavior } from '../../../behaviors/types.js';
import type { LoadEvent } from '../../../load/types.js';
import { countingProperty } from '../../../models/_test/property-fixture.js';
import type { StructPlugin, StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';

const cif = (name: string) =>
  readFileSync(new URL(`../../../../../../../data/examples/${name}`, import.meta.url), 'utf8');

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make() {
  p = (await testStructPlugin()) as StructPluginInternals;
  return p;
}

/** Frame-on-load's last run: a new object each run (headless, `camera.frame` is blocked: no view). */
const lastFrame = (q: StructPlugin) => q.behaviors.list().find((b) => b.id === 'camera.behavior.frame-on-load')?.last;

const load = (q: StructPlugin, name = '1crn.cif', origin?: 'url') =>
  q.commands.run('data.load-data', { data: cif(name), format: 'mmcif' }, origin ? { origin } : {});

describe('the `loaded` event', () => {
  it('goes out once the load’s step is recorded: what it made, its origin, whether the scene was empty', async () => {
    const q = await make();
    const heard: [LoadEvent, number][] = [];
    q.registry.listen('loaded', (e) => heard.push([e as LoadEvent, q.models.history.steps.value.length]));
    await load(q, '1crn.cif', 'url');
    await load(q, '1cbs_updated.cif');
    expect(heard).toHaveLength(2);
    const [[first, steps], [second]] = heard;
    expect(steps).toBe(1);
    expect(first).toMatchObject({ origin: 'url', first: true, camera: false, skipped: [], issues: [] });
    expect(first.structures).toHaveLength(1);
    expect(first.made.map((m) => m.kind)).toEqual(expect.arrayContaining(['structure', 'representation']));
    expect(second).toMatchObject({ origin: 'person', first: false });
  });

  it('none for a load that failed', async () => {
    const q = await make();
    const heard: unknown[] = [];
    q.registry.listen('loaded', (e) => heard.push(e));
    await q.commands.run('data.load-data', { data: 'hello', format: 'xyz123' });
    expect(heard).toHaveLength(0);
  });

  it('EC-391: a load inside a group reaches the behaviors when the group commits, never when it rolls back', async () => {
    const heard: LoadEvent[] = [];
    const Probe: StructBehavior = {
      id: 'probe.behavior.loads',
      label: 'Probe',
      params: {},
      triggers: [{ event: 'loaded' }],
      register(ctx) {
        ctx.event('loaded', (e) => heard.push(e));
        return { update() {}, unregister() {} };
      },
    };
    const q = await make();
    await q.behaviors.register(Probe);
    await q.commands.group('Load and fail', async (s) => {
      await s.run('data.load-data', { data: cif('1crn.cif'), format: 'mmcif' });
      expect(heard).toHaveLength(0);
      throw new Error('rolled back');
    });
    expect(heard).toHaveLength(0);
    await q.commands.group('Load', async (s) => {
      await s.run('data.load-data', { data: cif('1crn.cif'), format: 'mmcif' });
      expect(heard).toHaveLength(0);
    });
    expect(heard).toHaveLength(1);
  });
});

describe('a load that composes an open counts only what it made itself', () => {
  async function savedSession() {
    const source = await make();
    await load(source);
    const saved = await source.commands.run('session.save', { form: 'archive' });
    await source.dispose();
    return (saved as { value: { bytes: Uint8Array } }).value.bytes;
  }

  it('one session dropped is one `loaded` (the open’s, with its camera)', async () => {
    const bytes = await savedSession();
    const q = await make();
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    await q.commands.run('data.load-files', { files: [{ name: 'a.molsx', bytes }] });
    await q.settle();
    expect(heard).toMatchObject([{ camera: true }]);
  });

  it('a session dropped with a .cif: the .cif’s event has no camera and is framed; properties once a structure', async () => {
    const bytes = await savedSession();
    const q = await make();
    const prop = countingProperty('p-drop');
    q.host.engine.customStructureProperties.register(prop.provider, false);
    await q.behaviors.update('scene.behavior.properties-on-load', { properties: ['p-drop'] });
    await q.behaviors.setEnabled('scene.behavior.properties-on-load', true);
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    const files = [
      { name: 'a.molsx', bytes },
      { name: '1cbs.cif', bytes: new TextEncoder().encode(cif('1cbs_updated.cif')) },
    ];
    await q.commands.run('data.load-files', { files });
    await q.settle();
    expect(heard.map((e) => [e.camera, e.structures.length])).toEqual([
      [true, 1],
      [false, 1],
    ]);
    expect(lastFrame(q)?.command).toBe('camera.frame');
    expect(prop.computed()).toBe(2);
  });
});

describe('`camera.behavior.frame-on-load`', () => {
  it('runs `camera.frame` after the first load into an empty scene, not the next; `every-load` after each', async () => {
    const q = await make();
    await load(q);
    await q.settle();
    const first = lastFrame(q);
    // headless: no view to frame, so the run is blocked, said by `when`
    expect(first).toMatchObject({ command: 'camera.frame', outcome: { ok: false, code: 'blocked' } });
    await load(q, '1cbs_updated.cif');
    await q.settle();
    expect(lastFrame(q)).toBe(first);
    await q.behaviors.update('camera.behavior.frame-on-load', { when: 'every-load' });
    await load(q, '1cbs_updated.cif');
    await q.settle();
    expect(lastFrame(q)).not.toBe(first);
    expect(lastFrame(q)?.command).toBe('camera.frame');
  });

  it('a load that sets the camera itself (a session) is not framed; off is never', async () => {
    const source = await make();
    await load(source);
    const saved = await source.commands.run('session.save', { form: 'archive' });
    await source.dispose();
    const q = await make();
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    const bytes = (saved as { value: { bytes: Uint8Array } }).value.bytes;
    const opened = await q.commands.run('session.open', { file: { name: 'a.molsx', bytes } });
    expect(opened.ok).toBe(true);
    await q.settle();
    expect(heard).toMatchObject([{ camera: true, first: true }]);
    expect(lastFrame(q)).toBeUndefined();
    // through the files dispatcher too
    await q.commands.run('session.clear', { confirm: true });
    await q.commands.run('data.load-files', { files: [{ name: 'b.molsx', bytes }] });
    await q.settle();
    expect(lastFrame(q)).toBeUndefined();
    await q.behaviors.setEnabled('camera.behavior.frame-on-load', false);
    await q.commands.run('session.clear', { confirm: true });
    await load(q);
    await q.settle();
    expect(lastFrame(q)).toBeUndefined();
  });
});
