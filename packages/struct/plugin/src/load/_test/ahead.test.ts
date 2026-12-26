/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A load under way (plugin › Loading): its files read before the lane, the order, what waits for it, Undo, its row.

import { until } from '@molstar/test-harness/wait';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Mvs } from '../../features/mvs/index.js';
import { Snapshots } from '../../features/snapshots/index.js';
import { Trajectory } from '../../features/trajectory/index.js';
import { Volume } from '../../features/volume/index.js';
import type { StructPlugin } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { asked, close, entry, make, makeFull, names, person, rows, server, serve, steps, turn } from './held-server.js';

beforeEach(serve);
afterEach(close);

describe('what is read before the lane', () => {
  type Way = [string, StructFeature[], string, object, string[]];
  const at = (name: string) => `https://a.test/${name}`;
  it.each<Way>([
    ['an entry', [], 'data.load-entry', { ids: '1cbs' }, ['1cbs.cif']],
    ['an entry of an index', [], 'data.load-entry', { ids: 'P12345', source: 'ix' }, ['af', '1crn.cif']],
    ['an address', [], 'data.load-url', { url: at('1crn.cif'), format: 'mmcif' }, ['1crn.cif']],
    ['a data node', [], 'data.download', { url: at('1crn.cif') }, ['1crn.cif']],
    ['a map', [Volume], 'data.load-volume', { url: at('map.ccp4'), format: 'ccp4' }, ['map.ccp4']],
    [
      'a MolViewSpec, its files too',
      [Snapshots, Mvs],
      'data.load-mvs',
      { url: at('scene.mvsj') },
      ['scene.mvsj', '1crn.cif'],
    ],
    [
      'a MolViewSpec by its address',
      [Snapshots, Mvs],
      'data.load-url',
      { url: at('scene.mvsj'), format: 'auto' },
      ['scene.mvsj'],
    ],
  ])('%s: another edit runs meanwhile, each file is asked for once', async (_n, features, id, args, files) => {
    const q = await make(features);
    const r = q.commands.run(id as never, args as never) as Promise<{ ok: boolean; message?: string }>;
    for (const f of files) {
      await asked(f);
      expect(q.commands.running.value).toBeUndefined();
      expect((await q.commands.run('test.edit' as never)).ok).toBe(true);
      expect(q.models.scene.roots.value).toEqual([]);
      server.answer(f);
    }
    // (what a MolViewSpec opened by its address reads itself)
    server.open = true;
    server.answer('1crn.cif');
    expect(await r).toMatchObject({ ok: true });
    expect(new Set(server.asked).size).toBe(server.asked.length);
  });

  it('a trajectory: both parts', async () => {
    const q = await make([Trajectory]);
    void q.commands.run('data.load-trajectory', {
      model: { url: at('1crn.cif'), format: 'mmcif' },
      coordinates: { url: at('x.dcd'), format: 'dcd' },
    });
    await asked('1crn.cif');
    await asked('x.dcd');
    expect(q.commands.running.value).toBeUndefined();
  });

  it('a person’s pick and a form too', async () => {
    const q = await make();
    const r = q.commands.open('data.load-entry', { values: { ids: '1crn' } });
    if (r.kind === 'form') void r.invocation.confirm();
    await asked('1crn.cif');
    expect(q.commands.running.value).toBeUndefined();
    expect(q.commands.active.value).toBeUndefined();
    server.answer('1crn.cif');
    await until(() => names(q).length === 1);
  });

  it('a refused address, or a link’s run, reads nothing', async () => {
    const q = await make();
    const url = 'https://other.test/x.cif';
    const said = await q.commands.run('data.load-url', { url }, { origin: 'url' });
    expect(said).toMatchObject({ ok: false, detail: { code: expect.stringContaining('struct.security') } });
    expect((await entry(q, '1crn', { origin: 'link' })).ok).toBe(false);
    expect(server.asked).toEqual([]);
  });

  it('a file that is not there: asked for once, said as the load says it, its row with Retry', async () => {
    const q = await make();
    server.open = true;
    const r = await entry(q, '9xyz');
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.entry-not-found' } });
    expect(server.asked).toEqual(['9xyz.cif']);
    expect(rows(q)).toEqual([`9XYZ failed ${(r as { message: string }).message}`]);
    const [{ id }] = q.models.loads.state.value;
    q.models.loads.retry(id);
    expect(rows(q)).toEqual(['9XYZ reading']);
    await until(() => rows(q)[0]?.startsWith('9XYZ failed') === true);
    expect(server.asked).toEqual(['9xyz.cif', '9xyz.cif']);
    q.models.loads.dismiss(q.models.loads.state.value[0].id);
    expect(rows(q)).toEqual([]);
  });

  it('Retry has the rights the load had, never more', async () => {
    const q = await make();
    const url = 'https://other.test/x.cif';
    await q.commands.run('data.load-url', { url }, { origin: 'url' });
    q.models.loads.retry(q.models.loads.state.value[0].id);
    await until(() => rows(q)[0]?.includes('failed') === true);
    expect(server.asked).toEqual([]);
  });

  it('Cancel stops the request: no step, no row, no failure', async () => {
    const q = await make();
    const r = entry(q, '1crn', person);
    await asked('1crn.cif');
    q.models.loads.cancel(q.models.loads.state.value[0].id);
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect([server.aborted, steps(q), rows(q)]).toEqual([['1crn.cif'], [], []]);
  });
});

describe('the order of loads', () => {
  it('two at once are read together and land as they were asked for', async () => {
    const q = await make();
    const a = entry(q, '1cbs');
    const b = entry(q, '1crn');
    await asked('1cbs.cif');
    await asked('1crn.cif');
    server.answer('1crn.cif');
    await until(() => rows(q)[1] === '1CRN waiting 1CBS');
    expect(names(q)).toEqual([]);
    server.answer('1cbs.cif');
    await Promise.all([a, b]);
    expect(names(q)).toEqual(['1CBS', '1CRN']);
    expect(steps(q)).toEqual(['1CRN', '1CBS']);
    expect(rows(q)).toEqual([]);
  });

  it('one that fails, or is stopped, holds nobody', async () => {
    const q = await make();
    const a = entry(q, '9xyz');
    const b = entry(q, '1cbs');
    const c = entry(q, '1crn');
    server.answer('1crn.cif');
    server.answer('9xyz.cif');
    expect((await a).ok).toBe(false);
    await until(() => rows(q).includes('1CRN waiting 1CBS'));
    q.models.loads.cancel(q.models.loads.state.value.find((l) => l.label === '1CBS')!.id);
    await b;
    expect((await c).ok).toBe(true);
    expect(names(q)).toEqual(['1CRN']);
  });
});

describe('Undo while a load is read', () => {
  it('stops it when nothing was done since: no step, no redo', async () => {
    const q = await make();
    const r = entry(q, '1crn', person);
    await asked('1crn.cif');
    expect(await q.commands.run('history.undo')).toMatchObject({ ok: true, message: 'Stopped loading 1CRN' });
    expect((await r).ok).toBe(false);
    expect([steps(q), q.models.history.redoable.value, rows(q)]).toEqual([[], [], []]);
  });

  it('takes back what was done since, and the load goes on', async () => {
    const q = await make();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    const r = entry(q, '1crn');
    await asked('1crn.cif');
    const [ref] = q.models.scene.resolveStructures().refs;
    const target = { structures: [ref], select: { address: 'A' } };
    expect((await q.commands.run('representation.color' as never, { target, color: 'red' } as never)).ok).toBe(true);
    expect(steps(q)).toHaveLength(2);
    expect((await q.commands.run('history.undo')).ok).toBe(true);
    expect([steps(q).length, rows(q)]).toEqual([1, ['1CRN reading']]);
    server.answer('1crn.cif');
    expect((await r).ok).toBe(true);
  });
});

describe('an edit of what is loading', () => {
  const color = (q: StructPlugin, args: object = {}, o: object = {}) =>
    q.commands.run(
      'representation.color' as never,
      { target: 'chain A', color: 'red', ...args } as never,
      o as never,
    ) as Promise<{
      ok: boolean;
      message?: string;
      detail?: { code?: string };
    }>;

  it('a press with nothing loaded waits for the first load', async () => {
    const q = await make();
    const load = entry(q, '1crn', person);
    const r = color(q, { target: 'A' }, person);
    await asked('1crn.cif');
    await turn();
    expect(q.commands.running.value).toBeUndefined();
    server.answer('1crn.cif');
    await load;
    expect(await r).toMatchObject({ ok: true });
    expect(steps(q)).toHaveLength(2);
  });

  it('code that names no structure waits for its own load; one that names one there does not', async () => {
    const q = await make();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    const [ref] = q.models.scene.resolveStructures().refs;
    const load = entry(q, '1crn');
    await asked('1crn.cif');
    const ended: string[] = [];
    const waits = color(q, { target: 'A' }).then((r) => ended.push(`waited ${r.ok}`));
    const named = await color(q, { target: { structures: [ref], select: { address: 'A' } } });
    expect(named).toMatchObject({ ok: true });
    // a person means what is on screen
    expect(await color(q, { target: 'A' }, person)).toMatchObject({ ok: true });
    // another origin's code asked for no load
    expect(await color(q, { target: 'A' }, { origin: 'script' })).toMatchObject({ ok: true });
    await turn();
    expect(ended).toEqual([]);
    server.answer('1crn.cif');
    await load;
    await waits;
    expect(ended).toEqual(['waited true']);
  });

  it('is refused when the load did not land, naming it', async () => {
    const q = await make();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    void entry(q, '9xyz');
    await asked('9xyz.cif');
    const r = color(q, { target: 'A' });
    server.answer('9xyz.cif');
    const message = '9XYZ could not be loaded, so nothing was colored. Name a structure to change another.';
    expect(await r).toMatchObject({ ok: false, message, detail: { code: 'struct.load.missed' } });
  });

  it('a group by code waits whole; a person’s load is not waited for', async () => {
    const q = await make();
    server.answer('1cbs.cif');
    await entry(q, '1cbs');
    void entry(q, '1crn', person);
    await asked('1crn.cif');
    let ran = 0;
    const work = async () => void ran++;
    expect((await q.commands.group('G', work)).ok).toBe(true);
    const own = entry(q, '1grm');
    const waits = q.commands.group('G', work);
    await turn();
    expect(ran).toBe(1);
    server.answer('1crn.cif');
    server.answer('1grm.cif');
    await own;
    expect((await waits).ok).toBe(true);
    expect(ran).toBe(2);
  });
});

it('a scene replaced stops what was asked for before it, not after', async () => {
  const q = await make();
  const a = entry(q, '1cbs');
  await asked('1cbs.cif');
  const replaced = q.commands.run('test.replace' as never);
  const b = entry(q, '1crn');
  await replaced;
  expect(await a).toMatchObject({ ok: false, code: 'aborted' });
  expect(server.aborted).toEqual(['1cbs.cif']);
  server.answer('1crn.cif');
  expect((await b).ok).toBe(true);
  expect(names(q)).toEqual(['1CRN']);
});

it('a session opened or cleared stops the loads before it; one saved meanwhile has none of them', async () => {
  const q = await makeFull();
  server.answer('1cbs.cif');
  await entry(q, '1cbs');
  type Saved = { value: { name: string; bytes: Uint8Array } };
  const run = (id: string, args: object) => q.commands.run(id as never, args as never) as Promise<{ ok: boolean }>;
  const save = async () => ((await run('session.save', { form: 'archive' })) as unknown as Saved).value;
  const saved = await save();
  for (const [id, args] of [
    ['session.open', { file: saved }],
    ['session.clear', { confirm: true }],
  ] as const) {
    const load = entry(q, '1crn', person);
    await until(() => rows(q).includes('1CRN reading'));
    expect((await save()).bytes.length).toBeLessThan(saved.bytes.length + 1000);
    expect((await run(id, args)).ok).toBe(true);
    expect(await load).toMatchObject({ ok: false, code: 'aborted' });
    expect(rows(q)).toEqual([]);
  }
});

describe('its task: one, from the press to its end', () => {
  const list = (q: StructPlugin) => q.models.tasks.list.value;
  const root = (q: StructPlugin) => list(q).filter((t) => t.parent === undefined);

  it.each([
    ['an entry', [], 'data.load-entry', { ids: '1crn' }, 'Loading 1CRN'],
    ['an address', [], 'data.load-url', { url: 'https://a.test/1crn.cif' }, 'Loading 1crn.cif'],
    ['a map', [Volume], 'data.load-volume', { url: 'https://a.test/map.ccp4' }, 'Loading map.ccp4'],
    [
      'a trajectory',
      [Trajectory],
      'data.load-trajectory',
      {
        model: { url: 'https://a.test/1crn.cif', format: 'mmcif' },
        coordinates: { url: 'https://a.test/x.dcd', format: 'dcd' },
      },
      'Loading 1crn.cif',
    ],
  ] as [string, StructFeature[], string, object, string][])(
    '%s: its Cancel stops the request, and all of it is gone',
    async (_n, features, id, args, label) => {
      const q = await make(features);
      const r = q.commands.run(id as never, args as never, person as never) as Promise<object>;
      await until(() => server.asked.length > 0);
      await until(() => list(q).length > 1);
      expect(root(q).map((t) => t.label)).toEqual([label]);
      expect(q.models.tasks.cancel(root(q)[0].id)).toBe(true);
      expect(await r).toMatchObject({ ok: false, code: 'aborted' });
      expect([list(q), rows(q), steps(q)]).toEqual([[], [], []]);
      await until(() => server.aborted.length === server.asked.length);
      expect(q.issues.value).toEqual([]);
    },
  );

  it('one that waits for another says so, and is stopped so; one being built too', async () => {
    const q = await make();
    void entry(q, '1cbs', person);
    const b = entry(q, '1crn', person);
    server.answer('1crn.cif');
    await until(() => rows(q).includes('1CRN waiting 1CBS'));
    const task = root(q).find((t) => t.label === 'Loading 1CRN')!;
    expect(task.progress).toMatchObject({ label: 'After 1CBS' });
    q.models.tasks.cancel(task.id);
    expect(await b).toMatchObject({ ok: false, code: 'aborted' });
    server.answer('1cbs.cif');
    await until(() => rows(q).includes('1CBS building'));
    q.models.tasks.cancel(root(q)[0].id);
    await until(() => !list(q).length && !rows(q).length);
    expect([names(q), steps(q)]).toEqual([[], []]);
  });
});

it('a load that reads is waited for by settle, and ends with the plugin', async () => {
  const q = await make();
  const a = entry(q, '1crn');
  await asked('1crn.cif');
  let settled = false;
  const s = q.settle({ frames: false }).then(() => (settled = true));
  await turn();
  expect(settled).toBe(false);
  server.answer('1crn.cif');
  await s;
  expect(names(q)).toEqual(['1CRN']);
  expect((await a).ok).toBe(true);
  const b = entry(q, '1cbs');
  await asked('1cbs.cif');
  await q.dispose();
  expect((await b).ok).toBe(false);
  expect(server.aborted).toContain('1cbs.cif');
});
