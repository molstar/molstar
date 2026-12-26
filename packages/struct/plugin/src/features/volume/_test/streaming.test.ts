/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { OrderedSet } from '@molstar/core/data/int';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import { manualClock } from '../../../engine/ports.js';
import type { LoadResult } from '../../../load/types.js';
import { createStructPlugin, type StructPluginInternals } from '../../../plugin.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';
import { InitVolumeStreaming } from '@molstar/engine/behavior/dynamic/volume-streaming/transformers';
import { Download, RawData } from '@molstar/engine/state/transforms/data/fetch';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { VolumeStreaming } from '@molstar/engine/behavior/dynamic/volume-streaming/behavior';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { Volume } from '../index.js';
import { Focus } from '../../focus/index.js';
import { Selection } from '../../selection/index.js';
import { Move } from '../../move/index.js';
import { Shape } from '../../shape/index.js';
import { Tools } from '../../tools/index.js';
import type { StructFeature } from '../../../spec.js';
import { securityPartOf } from '../../security/index.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { fetchData } from '@molstar/core/util/data-source';
import { densityServerCif } from '../../../testing.js';
import { densityHeader } from './fixtures.js';

// Density streaming on fixture reads only (plugin › Volumes › Streaming): the density server is `fixture:ds`, its
// header and data answered here; the data read held until the test lets it go, so `settle` is seen waiting for it.

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

/** Reads by URL: the structure from the fixtures, the server's header, its data held at `gate`. */
class StreamingAssets extends DefaultAssetManager {
  readonly reads: string[] = [];
  /** The data reads' signals, in order. */
  readonly signals: (AbortSignal | undefined)[] = [];
  #open: () => void = () => {};
  gate = Promise.resolve();
  header = true;
  /** Whether the server has the data to give. */
  data = true;
  /** The header's detail levels. */
  levels = 1;

  constructor(readonly server = 'fixture:ds') {
    super();
  }

  /** The data reads from now on wait for `letGo`. */
  hold() {
    this.gate = new Promise<void>((resolve) => {
      this.#open = resolve;
    });
  }

  /** Lets the held data read go (not `release`: the asset manager's own, which the engine calls). */
  letGo() {
    this.#open();
  }

  override resolve<T extends DataType>(asset: Asset, type: T, options?: boolean | AssetManager.ResolveOptions) {
    if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
    const url = asset.url;
    this.reads.push(url);
    const file = (name: string, bytes: Uint8Array | string) => Asset.File(new File([bytes as BlobPart], name));
    if (url === 'fixture:1cbs_full.bcif')
      return super.resolve(file('1cbs_full.bcif', readFileSync(new URL('1cbs_full.bcif', Examples))), type, options);
    if (url === `${this.server}/x-ray/1cbs`) {
      if (!this.header)
        return Task.create(`Read ${url}`, async () => {
          throw new Error('404: no such entry');
        });
      return super.resolve(file('header.json', JSON.stringify(densityHeader(9, this.levels))), type, options);
    }
    if (url.startsWith(`${this.server}/x-ray/1cbs/`)) {
      // the data: held until released; as a network read, it ends when its signal aborts
      const signal = typeof options === 'object' ? options.signal : undefined;
      this.signals.push(signal);
      return Task.create(`Read ${url}`, async (ctx) => {
        await Promise.race([
          this.gate,
          new Promise<never>((_, reject) => {
            if (signal?.aborted) reject(signal.reason);
            signal?.addEventListener('abort', () => reject(signal.reason), { once: true });
          }),
        ]);
        if (!this.data) throw new Error('503: busy');
        return super.resolve(file('data.bcif', densityServerCif()), type, options).runInContext(ctx);
      });
    }
    return Task.create(`Read ${url}`, async () => {
      throw new Error(`Not a fixture: ${url}`);
    });
  }
}

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** A server on a public host the test's policy lets `person` and `host` read, no other origin. */
const Granted = 'https://ds.example.org';
const grantedToPerson = () => {
  const open = testSecurityDefaults({ hosts: ['ds.example.org'] });
  return { ...testSecurityDefaults(), person: open.person, host: open.host };
};

async function make(server: string | null = 'fixture:ds', extra: readonly StructFeature[] = []) {
  const assets = new StreamingAssets(server ?? 'fixture:ds');
  const spec = MinimalStructPluginSpec();
  p = (await createStructPlugin(
    {
      features: [...spec.features, Volume, ...extra],
      config: {
        security: { host: 'test', ...(server === Granted ? { test: grantedToPerson() } : {}) },
        volume: { streaming: { server } },
      },
    },
    { assets: () => ({ manager: assets }), clock: manualClock() },
  )) as StructPluginInternals;
  // no canvas: streaming reads the camera model
  return { q: p, assets };
}

async function load1cbs(q: StructPluginInternals) {
  const r = await q.api.data.loadUrl({ url: 'fixture:1cbs_full.bcif' });
  if (!r.ok) throw new Error(r.message);
  return (r.value as LoadResult).structures[0];
}

describe('volume.set-streaming', () => {
  it('a file whose entry id is the extended form asks the server by its last four', async () => {
    const { q, assets } = await make();
    const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8').replace(
      /_entry\.id( +)1CBS/,
      '_entry.id$1pdb_00001cbs',
    );
    const r = await q.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const structure = (r.value as LoadResult).structures[0];
    expect(await q.api.volume.setStreaming({ structure, view: 'cell' })).toMatchObject({ ok: true });
    expect(assets.reads).toContain('fixture:ds/x-ray/1cbs');
  });

  it("settle waits for a streamed read: pending until the server's data arrives", async () => {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    const dataReads = () => assets.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/')).length;
    // the first density: the run waits for its data (the old density kept until the new one arrives)
    assets.hold();
    const on = q.api.volume.setStreaming({ structure, view: 'cell' });
    await until(() => dataReads() > 0);
    // the header read through the asset manager (the engine's `fetch`, routed)
    expect(assets.reads).toContain('fixture:ds/x-ray/1cbs');
    const first = await q.settle({ timeoutMs: 20, onTimeout: 'resolve', frames: false });
    expect(first.settled).toBe(false);
    assets.letGo();
    expect(await on).toMatchObject({ ok: true, result: { changed: true } });
    expect((await q.settle({ frames: false })).settled).toBe(true);

    // around the focus: a focus moves the box, the behavior's own query, counted as `streaming` until its data arrives
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    assets.hold();
    const reads = dataReads();
    const engine = q.host.engine;
    const s = engine.state.data.cells.get(structure)!.obj!.data as Structure;
    engine.managers.structure.focus.setFromLoci(StructureElement.Loci.firstResidue(StructureElement.Loci.all(s)));
    await until(() => dataReads() > reads);
    const moving = await q.settle({ timeoutMs: 20, onTimeout: 'resolve', frames: false });
    expect(moving.settled).toBe(false);
    expect(moving.pending.map((w) => w.kind)).toContain('streaming');
    assets.letGo();
    expect((await q.settle({ frames: false })).settled).toBe(true);

    // the same again changes nothing; off removes the density, one step
    const again = await q.api.volume.setStreaming({ structure, view: 'selection' });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
    const steps = q.models.history.steps.value.length;
    await q.api.volume.setStreaming({ structure, on: false });
    expect(q.models.history.steps.value.length).toBe(steps + 1);
    const off = await q.api.volume.setStreaming({ structure, on: false });
    expect(off).toMatchObject({ ok: true, result: { changed: false } });
  });

  it('a `focus.set` reaches the density stream once, so the box around the focus is made and stays', async () => {
    const { q } = await make('fixture:ds', [Selection, Focus]);
    const structure = await load1cbs(q);
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    const engine = q.host.engine;
    const focus = engine.managers.structure.focus;
    await q.api.focus.clear({});
    await q.settle({ frames: false });
    // what the stream hears: the entries after the subscription's own replay
    const heard: unknown[] = [];
    const sub = focus.behaviors.current.subscribe((e) => heard.push(e));
    heard.length = 0;
    expect(await q.api.focus.set({ target: 'polymer' })).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    sub.unsubscribe();
    expect(heard).toHaveLength(1);
    const behavior = [...engine.state.data.cells.values()].find((c) =>
      c.transform.transformer.id.includes('streaming-behavior'),
    )!;
    const view = (behavior.transform.params as VolumeStreaming.Params).entry.params.view as {
      name: string;
      params: { topRight: number[] };
    };
    expect(view.name).toBe('selection-box');
    expect(view.params.topRight.some((v) => v !== 0)).toBe(true);
  });

  it('a change of the surroundings’ radius keeps the density box around the focus', async () => {
    const { q } = await make('fixture:ds', [Selection, Focus]);
    const structure = await load1cbs(q);
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    await q.api.focus.set({ target: 'polymer' });
    await q.settle({ frames: false });
    const engine = q.host.engine;
    const view = () =>
      (
        [...engine.state.data.cells.values()].find((c) => c.transform.transformer.id.includes('streaming-behavior'))!
          .transform.params as VolumeStreaming.Params
      ).entry.params.view as { params: { topRight: number[] } };
    const box = JSON.stringify(view().params.topRight);
    expect(view().params.topRight.some((v) => v !== 0)).toBe(true);
    await q.api.focus.set({ target: 'polymer', radius: 8 });
    await q.settle({ frames: false });
    expect(JSON.stringify(view().params.topRight)).toBe(box);
  });

  it('boxify (v5’s Boxify) makes the selection box permanent: one step, the view becomes `box`, the focus no longer moves it', async () => {
    const { q } = await make();
    const structure = await load1cbs(q);
    // not streamed, or streamed around the whole cell: refused with its code
    expect(await q.api.volume.boxifyStreaming({ structure })).toMatchObject({
      ok: false,
      detail: { code: 'struct.volume.not-boxable' },
    });
    await q.api.volume.setStreaming({ structure, view: 'cell' });
    expect(await q.api.volume.boxifyStreaming({ structure })).toMatchObject({
      ok: false,
      detail: { code: 'struct.volume.not-boxable' },
    });
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    // nothing selected yet
    expect(await q.api.volume.boxifyStreaming({ structure })).toMatchObject({
      ok: false,
      detail: { code: 'struct.volume.not-boxable' },
    });
    const engine = q.host.engine;
    const s = engine.state.data.cells.get(structure)!.obj!.data as Structure;
    engine.managers.structure.focus.setFromLoci(StructureElement.Loci.firstResidue(StructureElement.Loci.all(s)));
    await q.settle({ frames: false });
    const steps = q.models.history.steps.value.length;
    expect(await q.api.volume.boxifyStreaming({ structure })).toMatchObject({ ok: true, result: { changed: true } });
    expect(q.models.history.steps.value.length).toBe(steps + 1);
    const state = await q.api.volume.getStreaming({ structure });
    expect(state.ok && state.value).toMatchObject({ view: 'box' });
    // the focus moves on: the box stays
    const behavior = [...engine.state.data.cells.values()].find((c) =>
      c.transform.transformer.id.includes('streaming-behavior'),
    )!;
    const box = JSON.stringify((behavior.transform.params as VolumeStreaming.Params).entry.params.view);
    engine.managers.structure.focus.clear();
    await q.settle({ frames: false });
    expect(JSON.stringify((behavior.transform.params as VolumeStreaming.Params).entry.params.view)).toBe(box);
    // boxed already: refused (it is no longer a selection's box)
    expect(await q.api.volume.boxifyStreaming({ structure })).toMatchObject({ ok: false });
  });

  it("v5's views' params: a static box by its corners, around the camera its radius and detail, auto's selection detail", async () => {
    const { q, assets } = await make();
    // a server of eight detail levels: v5's selection detail (6) is in range
    assets.levels = 8;
    const structure = await load1cbs(q);
    const engine = q.host.engine;
    const view = () => {
      const behavior = [...engine.state.data.cells.values()].find((c) =>
        c.transform.transformer.id.includes('streaming-behavior'),
      )!;
      return (behavior.transform.params as VolumeStreaming.Params).entry.params.view as {
        name: string;
        params: Record<string, unknown>;
      };
    };
    const read = async () => {
      const r = await q.api.volume.getStreaming({ structure });
      return r.ok ? r.value! : undefined;
    };
    // auto: v5's selection detail (6, the server's highest at most)
    await q.api.volume.setStreaming({ structure });
    expect(view()).toMatchObject({ name: 'auto', params: { selectionDetailLevel: 6 } });
    await q.api.volume.setStreaming({ structure, selectionDetail: 2, radius: 7 });
    expect(await read()).toMatchObject({ view: 'auto', radius: 7, selectionDetail: 2 });
    // around the camera: v5's radius (0.5 of the field of view) and dynamic detail (0) when switched to, then set
    await q.api.volume.setStreaming({ structure, view: 'camera-target' });
    expect(view()).toMatchObject({ name: 'camera-target', params: { radius: 0.5, dynamicDetailLevel: 0 } });
    await q.api.volume.setStreaming({ structure, radius: 0.25, dynamicDetail: 1 });
    expect(view()).toMatchObject({ name: 'camera-target', params: { radius: 0.25, dynamicDetailLevel: 1 } });
    expect(await read()).toMatchObject({ view: 'camera-target', radius: 0.25, dynamicDetail: 1 });
    // the static box: the structure's bounds by default (v5's), or the corners given
    await q.api.volume.setStreaming({ structure, view: 'box' });
    const { min, max } = (engine.state.data.cells.get(structure)!.obj!.data as Structure).boundary.box;
    expect(await read()).toMatchObject({ view: 'box', box: { min: [...min], max: [...max] } });
    expect(await q.api.volume.setStreaming({ structure, box: { min: [1, 2, 3], max: [10, 20, 30] } })).toMatchObject({
      ok: true,
    });
    expect(await read()).toMatchObject({ view: 'box', box: { min: [1, 2, 3], max: [10, 20, 30] } });
    // corners that are not: refused before the engine sees them
    for (const box of [
      { min: [1, 2], max: [3, 4, 5] },
      { min: [10, 0, 0], max: [1, 1, 1] },
      { min: [0, 0, Number.NaN], max: [1, 1, 1] },
      // a zero-size box, no box
      { min: [1, 2, 3], max: [1, 2, 3] },
      null,
    ])
      expect(await q.api.volume.setStreaming({ structure, box: box as never })).toMatchObject({
        ok: false,
        detail: { code: 'struct.volume.bad-box' },
      });
    // corners with another view: said, never dropped
    expect(
      await q.api.volume.setStreaming({ structure, view: 'cell', box: { min: [1, 2, 3], max: [10, 20, 30] } }),
    ).toMatchObject({ ok: false, detail: { code: 'struct.volume.box-view' } });
  });

  it('turned on and stopped by its signal: the read stops, nothing is left, no step', async () => {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    const [cells, steps] = [q.host.engine.state.data.cells.size, q.models.history.steps.value.length];
    assets.hold();
    const stop = new AbortController();
    const on = q.commands.run('volume.set-streaming', { structure, view: 'cell' }, { signal: stop.signal } as never);
    await until(() => assets.signals.length > 0);
    stop.abort();
    expect((await on).ok).toBe(false);
    expect(q.models.log?.entries?.value.filter((e) => e.type === 'error') ?? []).toEqual([]);
    expect(assets.signals[0]?.aborted).toBe(true);
    expect([q.host.engine.state.data.cells.size, q.models.history.steps.value.length]).toEqual([cells, steps]);
    assets.letGo();
    expect(await q.api.volume.setStreaming({ structure, view: 'cell' })).toMatchObject({ ok: true });
  });

  it('a header that fails is the run’s failure with Retry; no server is refused; no entry id streams nothing', async () => {
    const { q, assets } = await make();
    assets.header = false;
    const structure = await load1cbs(q);
    const failed = await q.api.volume.setStreaming({ structure });
    expect(failed).toMatchObject({ ok: false, detail: { code: 'struct.volume.stream-failed' } });
    await q.dispose();

    const none = await make(null);
    const s = await load1cbs(none.q);
    const refused = await none.q.api.volume.setStreaming({ structure: s });
    expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.volume.no-server' } });
    await none.q.dispose();

    const gro = await make();
    const r = await gro.q.api.data.loadData({
      data: readFileSync(new URL('test.gro', Examples), 'utf8'),
      format: 'gro',
    });
    const g = (r.value as LoadResult).structures[0];
    const nothing = await gro.q.api.volume.setStreaming({ structure: g });
    expect(nothing).toMatchObject({ ok: false, detail: { code: 'struct.volume.no-density' } });
  });
});

describe('its region is read beside the lane', () => {
  const dataReads = (a: StreamingAssets) => a.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/')).length;
  const stateOf = async (q: StructPluginInternals, structure: string) => {
    const r = await q.commands.run('volume.get-streaming', { structure });
    if (!r.ok) throw new Error(r.message);
    return r.value as import('../index.js').StreamingState;
  };
  const counts = (q: StructPluginInternals) => [
    q.host.engine.state.data.cells.size,
    q.models.history.steps.value.length,
  ];
  /** Turned on with its region held: the answer still to come, the node there. */
  async function turningOn(options: object = {}) {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    const before = counts(q);
    assets.hold();
    let answered = false;
    const on = q.commands
      .run('volume.set-streaming', { structure, view: 'cell' }, options as never)
      .finally(() => (answered = true));
    await until(() => dataReads(assets) > 0);
    return { q, assets, structure, before, on, isAnswered: () => answered };
  }

  it('the node is there and says so, other edits run, and the answer comes with the region', async () => {
    const { q, assets, structure, on, isAnswered } = await turningOn();
    expect(q.models.scene.children(structure, 'other').value.map((n) => n.kind)).toEqual(['density']);
    expect(await stateOf(q, structure)).toMatchObject({ on: true, state: 'waiting', reading: true });
    // an edit through the lane, and one of the engine's own state
    expect(await q.commands.run('scene.set-visibility', { node: structure, visible: true })).toMatchObject({
      ok: true,
    });
    const { engine } = q.host;
    await engine.build().toRoot().apply(RawData, { data: 'a' }, { ref: 'beside' }).commit();
    expect(engine.state.data.cells.get('beside')?.status).toBe('ok');
    expect(isAnswered()).toBe(false);
    assets.letGo();
    expect(await on).toMatchObject({ ok: true, result: { changed: true } });
    expect(await stateOf(q, structure)).toMatchObject({ on: true, state: 'on' });
  });

  it('undone while it loads: the node goes, the read stops, the command ends', async () => {
    const { q, assets, structure, before, on } = await turningOn();
    expect(await q.commands.run('history.undo')).toMatchObject({ ok: true });
    await on;
    expect(assets.signals[0]?.aborted).toBe(true);
    expect(counts(q)).toEqual(before);
    expect((await q.settle({ frames: false })).settled).toBe(true);
    expect(await stateOf(q, structure)).toMatchObject({ on: false, state: 'off' });
  });

  it('its structure removed or hidden stops the read; shown again, it is read', async () => {
    const { q, assets, structure, on } = await turningOn();
    await q.commands.run('scene.set-visibility', { node: structure, visible: false });
    expect(await on).toMatchObject({ ok: true });
    expect(assets.signals[0]?.aborted).toBe(true);
    expect(await stateOf(q, structure)).toMatchObject({ on: true, state: 'waiting' });
    expect((await stateOf(q, structure)).reading).toBeUndefined();
    await q.commands.run('scene.set-visibility', { node: structure, visible: true });
    await until(() => dataReads(assets) > 1);
    await q.commands.run('structure.remove', { structure });
    expect(assets.signals[1]?.aborted).toBe(true);
    expect((await q.settle({ frames: false })).settled).toBe(true);
  });

  it('a region that fails is the command’s failure and the node’s, one step; Retry reads it again', async () => {
    const { q, assets, structure, on } = await turningOn();
    assets.data = false;
    assets.letGo();
    expect(await on).toMatchObject({ ok: false, detail: { code: 'struct.volume.stream-failed' } });
    expect(await stateOf(q, structure)).toMatchObject({ state: 'failed', message: expect.stringContaining('503') });
    assets.data = true;
    expect(await q.commands.run('volume.set-streaming', { structure, view: 'cell', retry: true })).toMatchObject({
      ok: true,
    });
    expect(await stateOf(q, structure)).toMatchObject({ on: true, state: 'on' });
  });

  it('a session saved meanwhile opens and reads again', async () => {
    const { q, assets, on } = await turningOn();
    const saved = q.host.engine.state.data.getSnapshot();
    assets.letGo();
    await on;
    await q.host.engine.runTask(q.host.engine.state.data.setSnapshot(saved));
    await q.settle({ frames: false });
    const behavior = [...q.host.engine.state.data.cells.values()].find((c) =>
      c.transform.transformer.id.includes('create-volume-streaming-behavior'),
    )!.obj!.data as VolumeStreaming.Behavior;
    expect(Object.keys(behavior.channels).length).toBeGreaterThan(0);
  });

  it('a job of its queue that fails leaves nobody waiting', async () => {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    await q.api.volume.setStreaming({ structure, view: 'cell' });
    const behavior = behaviorOf(q) as unknown as { enqueue(job: () => Promise<void>): void };
    assets.hold();
    const moving = q.commands.run('volume.set-streaming', { structure, box: boxAt(0) });
    behavior.enqueue(() => Promise.reject(new Error('a job that fails')));
    assets.letGo();
    expect(await moving).toMatchObject({ ok: true });
    expect((await q.settle({ frames: false })).settled).toBe(true);
  });

  it('in a group it has the lane: the run waits for its region there', async () => {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    await q.commands.group('a density', (g) => g.run('volume.set-streaming', { structure, view: 'cell' }));
    expect(dataReads(assets)).toBeGreaterThan(0);
    expect(await stateOf(q, structure)).toMatchObject({ state: 'on' });
  });
});

const boxAt = (a: number) => ({ min: [a, a, a], max: [a + 5, a + 5, a + 5] });
const behaviorCell = (q: StructPluginInternals) =>
  [...q.host.engine.state.data.cells.values()].find((c) =>
    c.transform.transformer.id.includes('create-volume-streaming-behavior'),
  )!;
const behaviorOf = (q: StructPluginInternals) => behaviorCell(q).obj!.data as VolumeStreaming.Behavior;

describe('one region after another', () => {
  const dataReads = (a: StreamingAssets) => a.reads.filter((u) => u.startsWith(`${a.server}/x-ray/1cbs/`)).length;
  const stateOf = async (q: StructPluginInternals, structure: string) => {
    const r = await q.commands.run('volume.get-streaming', { structure });
    if (!r.ok) throw new Error(r.message);
    return r.value as import('../index.js').StreamingState;
  };
  const set = (q: StructPluginInternals, structure: string, args: object, options: object = {}) =>
    q.commands.run('volume.set-streaming', { structure, ...args } as never, options as never);
  /** A stream with a box drawn. */
  async function drawn(server?: string, extra: readonly StructFeature[] = []) {
    const { q, assets } = await make(server, extra);
    const structure = await load1cbs(q);
    expect(await set(q, structure, { box: boxAt(0) }, { origin: 'person' })).toMatchObject({ ok: true });
    return { q, assets, structure };
  }

  it('a redo reads as who set it up: cells ok, one read, the lane free meanwhile', async () => {
    const { q, assets, structure } = await drawn(Granted);
    await q.commands.run('history.undo');
    assets.hold();
    const before = dataReads(assets);
    expect(await q.commands.run('history.redo')).toMatchObject({ ok: true });
    expect(await q.commands.run('scene.set-visibility', { node: structure, visible: true })).toMatchObject({
      ok: true,
    });
    assets.letGo();
    await q.settle({ frames: false });
    expect(behaviorCell(q).status).toBe('ok');
    expect(await stateOf(q, structure)).toMatchObject({ on: true, state: 'on' });
    expect(dataReads(assets)).toBe(before + 1);
    // the reads are on its cells' record: whoever may not make them may not have what they made
    const part = securityPartOf(q.config)!;
    expect(part.mayRead(behaviorCell(q), { origin: 'person' })).toBe(true);
    expect(part.mayRead(behaviorCell(q), { origin: 'file' })).toBe(false);
  });

  it('a story step listed with it reads as who set it up; the same cells a file says do not', async () => {
    const { Snapshots } = await import('../../snapshots/index.js');
    const { q, assets } = await make(Granted, [Snapshots]);
    const structure = await load1cbs(q);
    await q.commands.run('snapshot.add', { title: 'none' } as never);
    await set(q, structure, { view: 'cell' }, { origin: 'person' });
    await q.commands.run('snapshot.add', { title: 'density' } as never);
    const keys = q.models.snapshots.steps.value.map((s) => s.key);
    const said = JSON.parse(JSON.stringify(q.host.engine.state.data.getSnapshot()));
    expect(await q.commands.run('snapshot.apply', { key: keys[0] })).toMatchObject({ ok: true });
    const before = dataReads(assets);
    expect(await q.commands.run('snapshot.apply', { key: keys[1] }, { origin: 'link' } as never)).toMatchObject({
      ok: true,
    });
    await q.settle({ frames: false });
    expect(behaviorCell(q).status).toBe('ok');
    expect(dataReads(assets)).toBe(before + 1);
    // the same refs, said by a file
    await q.commands.run('snapshot.clear', {} as never);
    await set(q, structure, { on: false });
    const reads = dataReads(assets);
    for (const t of said.tree.transforms) t.version = `${t.version}-file`;
    await q.host.engine.runTask(q.host.engine.state.data.setSnapshot(said));
    await q.settle({ frames: false });
    expect(dataReads(assets)).toBe(reads);
  });

  it('a level set while the redraw waits for its turn stays', async () => {
    const { q, assets, structure } = await drawn();
    assets.hold();
    const moving = set(q, structure, { box: boxAt(10) });
    const before = assets.signals.length;
    await until(() => assets.signals.length >= before && assets.signals.length > 1);
    // the state is at work: the level queues behind it, the redraw behind the level
    const { engine } = q.host;
    let free = () => {};
    const slow = new Promise<void>((resolve) => (free = resolve));
    const resolved = vi
      .spyOn(assets, 'resolve')
      .mockImplementationOnce(
        () => Task.create('slow', async () => (await slow, { data: 'x', dispose() {} })) as never,
      );
    const working = engine
      .build()
      .toRoot()
      .apply(Download, { url: Asset.Url('fixture:slow'), isBinary: false })
      .commit();
    await until(() => resolved.mock.calls.length > 0);
    const level = set(q, structure, { channels: { '2fo-fc': { on: true, level: 2.5 } } });
    // (no event says a queued edit waits: time for each to queue)
    await new Promise((r) => setTimeout(r, 40));
    assets.letGo();
    await new Promise((r) => setTimeout(r, 80));
    free();
    await Promise.all([working, level, moving]);
    await q.settle({ frames: false });
    expect((await stateOf(q, structure)).channels[0].level).toBe(2.5);
    expect(await stateOf(q, structure)).toMatchObject({ box: { min: [10, 10, 10] } });
  });

  it('a region that fails over one drawn: the old stays, said with Retry, which keeps levels; back to the old, no failure', async () => {
    const { q, assets, structure } = await drawn();
    await set(q, structure, { channels: { '2fo-fc': { on: true, level: 2 } } });
    assets.data = false;
    expect(await set(q, structure, { box: boxAt(10) })).toMatchObject({ ok: false });
    expect(await stateOf(q, structure)).toMatchObject({ state: 'on', message: expect.stringContaining('503') });
    // an edit of a channel is not its failure
    expect(await set(q, structure, { channels: { '2fo-fc': { on: true, level: 2.5 } } })).toMatchObject({ ok: true });
    assets.data = true;
    const info = q.models.scene.children(structure, 'other').value[0].id;
    expect(await set(q, structure, { retry: true })).toMatchObject({ ok: true });
    const now = await stateOf(q, structure);
    expect(now.message).toBeUndefined();
    expect(now.channels[0].level).toBe(2.5);
    expect(now.ref).toBe(info);
    // one more fails; the drawn one asked for again is good
    assets.data = false;
    await set(q, structure, { box: boxAt(20) });
    expect(await set(q, structure, { box: boxAt(0) })).toMatchObject({ ok: true });
    expect((await stateOf(q, structure)).message).toBeUndefined();
  });

  it('a redo whose region fails says so, with Retry', async () => {
    const { q, assets, structure } = await drawn();
    await q.commands.run('history.undo');
    assets.data = false;
    await q.commands.run('history.redo');
    await q.settle({ frames: false });
    await until(() => q.models.density.committed(structure)?.state === 'failed');
    expect(await stateOf(q, structure)).toMatchObject({ state: 'failed', message: expect.stringContaining('503') });
    assets.data = true;
    expect(await set(q, structure, { retry: true })).toMatchObject({ ok: true });
    expect(await stateOf(q, structure)).toMatchObject({ state: 'on' });
  });

  it('a box change cancelled stops its read, and a read that never ends holds up no other', async () => {
    const { q, assets, structure } = await drawn();
    assets.hold();
    const stop = new AbortController();
    const n = assets.signals.length;
    const cancelled = set(q, structure, { box: boxAt(9) }, { signal: stop.signal });
    await until(() => assets.signals.length > n);
    stop.abort();
    expect(await cancelled).toMatchObject({ ok: false });
    expect(assets.signals[n]?.aborted).toBe(true);
    expect(await stateOf(q, structure)).toMatchObject({ state: 'on', box: { min: [0, 0, 0] } });
    // a read nobody answers, then a focus's, then a box
    const never = set(q, structure, { view: 'selection' });
    const { focus } = q.host.engine.managers.structure;
    const all = StructureElement.Loci.all(q.host.engine.state.data.cells.get(structure)!.obj!.data as Structure);
    await never;
    focus.setFromLoci(StructureElement.Loci.firstResidue(all));
    await until(() => assets.signals.length > n + 1);
    assets.gate = Promise.resolve();
    expect(await set(q, structure, { box: boxAt(3) })).toMatchObject({ ok: true });
    expect(assets.signals[n + 1]?.aborted).toBe(true);
    expect((await q.settle({ frames: false })).settled).toBe(true);
  });

  /** The state at work until `free`: what is asked of it meanwhile queues. */
  async function working(q: StructPluginInternals, assets: StreamingAssets) {
    let free = () => {};
    const slow = new Promise<void>((resolve) => (free = resolve));
    const resolved = vi
      .spyOn(assets, 'resolve')
      .mockImplementationOnce(
        () => Task.create('slow', async () => (await slow, { data: 'x', dispose() {} })) as never,
      );
    const done = q.host.engine
      .build()
      .toRoot()
      .apply(Download, { url: Asset.Url('fixture:slow'), isBinary: false })
      .commit();
    await until(() => resolved.mock.calls.length > 0);
    return { free, done };
  }
  const residue = (q: StructPluginInternals, structure: string, index: number) => {
    const s = q.host.engine.state.data.cells.get(structure)!.obj!.data as Structure;
    return StructureElement.Loci(s, [{ unit: s.units[0], indices: new Int32Array([index]) as never }]);
  };
  const turn = (ms: number) => new Promise((r) => setTimeout(r, ms));

  it('a node hidden before a session that shows it stays shown as a region is drawn', async () => {
    const { q, structure } = await drawn();
    const { data } = q.host.engine.state;
    const saved = data.getSnapshot();
    expect(await q.commands.run('scene.set-visibility', { node: structure, visible: false })).toMatchObject({
      ok: true,
    });
    await q.host.engine.runTask(data.setSnapshot(saved));
    expect(await set(q, structure, { box: boxAt(10) })).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    expect(!!data.tree.transforms.get(structure).state.isHidden).toBe(false);
    expect(!!data.cells.get(structure)!.state.isHidden).toBe(false);
  });

  it('of two focuses the last has the box, though the first was read as the second waited for its turn', async () => {
    const { q, assets, structure } = await drawn();
    await set(q, structure, { view: 'selection' });
    const { focus } = q.host.engine.managers.structure;
    const corner = () => {
      const { view } = (behaviorCell(q).transform.params as VolumeStreaming.Params).entry.params;
      return [...(view.params as { bottomLeft: ArrayLike<number> & Iterable<number> }).bottomLeft];
    };
    assets.hold();
    const n = assets.signals.length;
    focus.setFromLoci(residue(q, structure, 0));
    await until(() => assets.signals.length > n);
    const first = corner();
    const { free, done } = await working(q, assets);
    focus.setFromLoci(residue(q, structure, 600));
    // (no event says a queued edit waits: time for each to queue)
    await turn(40);
    assets.letGo();
    await turn(80);
    free();
    await done;
    await q.settle({ frames: false });
    expect(corner()).not.toEqual(first);
    const b = behaviorOf(q);
    expect(corner()).toEqual([
      ...(b as unknown as { getBoxFromLoci(l: unknown): { min: Iterable<number> } }).getBoxFromLoci(
        residue(q, structure, 600),
      ).min,
    ]);
    expect(b.region).toBe(assets.reads.filter((u) => u.includes('/box/')).at(-1));
  });

  it('a level set while the focus’s first region is read keeps the box around it', async () => {
    const { q, assets, structure } = await drawn();
    q.host.engine.managers.structure.focus.setFromLoci(residue(q, structure, 0));
    await q.settle({ frames: false });
    assets.hold();
    const n = assets.signals.length;
    const around = set(q, structure, { view: 'selection' });
    await until(() => assets.signals.length > n);
    expect(await set(q, structure, { channels: { '2fo-fc': { on: true, level: 2.5 } } })).toMatchObject({ ok: true });
    assets.letGo();
    expect(await around).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    expect(behaviorOf(q).isDrawn).toBe(true);
    expect((await stateOf(q, structure)).channels[0].level).toBe(2.5);
  });

  /** A camera the test moves. */
  function cameraOf(q: StructPluginInternals) {
    const listeners = new Set<() => void>();
    let x = 20;
    VolumeStreaming.setCamera(q.host.engine, {
      snapshot: () => ({ target: Vec3.create(x, 20, 20), position: Vec3.create(x, 20, 60), fov: 0.8 }) as never,
      listen: (f) => {
        listeners.add(f);
        return () => void listeners.delete(f);
      },
      aspect: () => 1,
    });
    return (to: number) => {
      x = to;
      for (const f of listeners) f();
    };
  }

  it('a camera that moves on lets the read under way end and be drawn; another view stops it', async () => {
    const { q, assets, structure } = await drawn();
    const move = cameraOf(q);
    expect(await set(q, structure, { view: 'camera-target' })).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    const shown = () => behaviorOf(q).channels['2fo-fc']!.data;
    const before = shown();
    assets.hold();
    const n = assets.signals.length;
    move(21);
    await until(() => assets.signals.length > n);
    // (at most one move each 500 ms is heard)
    move(22);
    await turn(600);
    move(23);
    await turn(600);
    expect(assets.signals[n]?.aborted).toBe(false);
    expect(assets.signals).toHaveLength(n + 1);
    // the first is drawn while the next is read
    const { gate } = assets;
    const letGo = assets.letGo.bind(assets);
    const first = gate.then(() => assets.hold());
    letGo();
    await first;
    await until(() => shown() !== before);
    await until(() => assets.signals.length > n + 1);
    assets.gate = Promise.resolve();
    expect(await set(q, structure, { box: boxAt(3) })).toMatchObject({ ok: true });
    expect(assets.signals[n + 1]?.aborted).toBe(true);
    expect((await q.settle({ frames: false })).settled).toBe(true);
  });

  it('a server that never answers is given up after a minute, said with Retry', async () => {
    const { q, assets, structure } = await drawn();
    assets.hold();
    const n = assets.signals.length;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const asked = set(q, structure, { box: boxAt(10) });
    while (assets.signals.length === n) await vi.advanceTimersByTimeAsync(1);
    await vi.advanceTimersByTimeAsync(60_000);
    vi.useRealTimers();
    expect(await Promise.race([asked, turn(500)])).toMatchObject({ ok: false });
    expect(assets.signals[n]?.aborted).toBe(true);
    expect(await stateOf(q, structure)).toMatchObject({ state: 'on', message: expect.stringContaining('60 s') });
  });

  it('a file’s cells under the ref of a stream that is on read as the file', async () => {
    const { q, assets } = await drawn(Granted);
    const { data } = q.host.engine.state;
    const said = JSON.parse(JSON.stringify(data.getSnapshot()));
    for (const t of said.tree.transforms) {
      t.version = `${t.version}-file`;
      const view = t.transformer.includes('streaming-behavior') && t.params.entry.params.view.params;
      if (view) Object.assign(view, { bottomLeft: [1, 1, 1], topRight: [9, 9, 9] });
    }
    const reads = () => assets.reads.filter((u) => u.startsWith(Granted)).length;
    const before = reads();
    await q.commands.group('open', () => q.host.engine.runTask(data.setSnapshot(said)), undefined, { origin: 'file' });
    await q.settle({ frames: false });
    expect(reads()).toBe(before);
    // nor later, in a run of the person's or none
    q.host.engine.managers.structure.focus.clear();
    await q.settle({ frames: false });
    expect(reads()).toBe(before);
  });

  it('a session file opened while it streams: nothing is read as the person', async () => {
    const { q, assets, structure } = await drawn(Granted);
    const saved = await q.commands.run('session.save', {});
    if (!saved.ok) throw new Error(saved.message);
    const file = saved.value as { name: string; bytes: Uint8Array };
    // its box is another now: what the file says has to be read
    expect(await set(q, structure, { box: boxAt(10) }, { origin: 'person' })).toMatchObject({ ok: true });
    const reads = () => assets.reads.filter((u) => u.startsWith(Granted)).length;
    const before = reads();
    expect(
      await q.commands.run('session.open', { file: { name: file.name, bytes: file.bytes } } as never, {
        origin: 'person',
      }),
    ).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    expect(reads()).toBe(before);
  });
});

describe('the engine’s own streaming, as in 5.x', () => {
  it('InitVolumeStreaming awaited has its first region', async () => {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    const { engine } = q.host;
    const cell = engine.state.data.cells.get(structure)!;
    const params = PD.getDefaultValues(InitVolumeStreaming.definition.params!(cell.obj as never, engine));
    assets.hold();
    let done = false;
    const run = engine
      .runTask(
        engine.state.data.applyAction(
          InitVolumeStreaming,
          { ...params, defaultView: 'cell', options: { ...params.options, serverUrl: 'fixture:ds' } },
          structure,
        ),
      )
      .then(() => (done = true));
    await until(() => assets.signals.length > 0);
    expect(done).toBe(false);
    assets.letGo();
    await run;
    const behavior = [...engine.state.data.cells.values()].find((c) =>
      c.transform.transformer.id.includes('create-volume-streaming-behavior'),
    )!.obj!.data as VolumeStreaming.Behavior;
    expect(Object.keys(behavior.channels).length).toBeGreaterThan(0);
  });
});

describe('streamed density in the scene and its read (the Density row, plugin › Volumes › Streaming)', () => {
  it('its structure’s Density node in Other with a channel node each; the read gives the form its values', async () => {
    const { q, assets } = await make('fixture:ds', [Shape, Tools, Move]);
    const structure = await load1cbs(q);
    const read = async () => {
      const r = await q.commands.run('volume.get-streaming', { structure });
      if (!r.ok) throw new Error(r.message);
      return r.value as import('../index.js').StreamingState;
    };
    // offered before it is on (one model, an entry id: EC-119)
    expect(await read()).toMatchObject({ offered: true, on: false, state: 'off' });
    expect(await q.api.volume.setStreaming({ structure, view: 'cell' })).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    const scene = q.models.scene;
    const other = scene.children(structure, 'other').value;
    expect(other.map((n) => [n.kind, n.label])).toEqual([['density', 'Density']]);
    const channels = scene.children(other[0].id).value;
    expect(channels.map((n) => [n.kind, n.label])).toEqual([
      ['density-channel', '2Fo-Fc'],
      ['density-channel', 'Fo-Fc(+ve)'],
      ['density-channel', 'Fo-Fc(−ve)'],
    ]);
    const on = await read();
    expect(on).toMatchObject({
      offered: true,
      on: true,
      ref: other[0].id,
      kind: 'x-ray',
      entry: '1cbs',
      server: 'fixture:ds',
      view: 'cell',
      detail: 0,
      details: ['1 · 100³ cells'],
    });
    // the defaults (views' Density): 2Fo-Fc at 1.5 σ, Fo-Fc at ±3 σ, green and red
    expect(on.channels.map((c) => [c.name, c.level, c.on])).toEqual([
      ['2fo-fc', 1.5, true],
      ['fo-fc(+ve)', 3, true],
      ['fo-fc(-ve)', -3, true],
    ]);
    expect(on.channels.map((c) => c.ref)).toEqual(channels.map((c) => c.id));
    expect(on.channels[1].stats).toEqual({ min: -1, max: 1, mean: 0, sigma: 0.25 });
    // a channel moves with its structure, never on its own (EC-102)
    const moved = await q.commands.run('move.start', { ref: channels[0].id });
    expect(moved).toMatchObject({ ok: false, detail: { code: 'struct.move.not-movable' } });
    expect(moved.message).toContain("streamed for '1CBS': move the structure");

    // v5's channel params: color, opacity, wireframe; a channel's eye
    await q.api.volume.setStreaming({
      structure,
      channels: { '2fo-fc': { on: false, color: 0x112233, opacity: 0.5, wireframe: true } },
    });
    await q.settle({ frames: false });
    expect((await read()).channels[0]).toMatchObject({ on: false, color: 0x112233, opacity: 0.5, wireframe: true });

    // a changed request keeps the shown density (its nodes) until the new one arrives (EC-116)
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    await q.settle({ frames: false });
    assets.hold();
    const changing = q.api.volume.setStreaming({ structure, radius: 9 });
    // no event says the new read began (a negative has no condition): one turn, then the old density is asserted shown
    await new Promise((r) => setTimeout(r, 0));
    expect(scene.children(structure, 'other').value.map((n) => n.kind)).toEqual(['density']);
    expect(scene.children(other[0].id).value).toHaveLength(3);
    assets.letGo();
    await changing;
    await q.settle({ frames: false });
    expect(await read()).toMatchObject({ view: 'selection', radius: 9 });
  });
});

describe('streaming headless: the camera model, no canvas', () => {
  const boxReads = (a: StreamingAssets) => a.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/box/'));

  it('around the camera: the box follows the camera model, written with no view attached', async () => {
    const { q, assets } = await make();
    expect(q.host.engine.canvas3d).toBeUndefined();
    const structure = await load1cbs(q);
    expect(await q.api.volume.setStreaming({ structure, view: 'camera-target' })).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    const first = boxReads(assets);
    expect(first.length).toBeGreaterThan(0);
    // the load framed the camera headless: the box is around the structure (away from the origin), not the origin
    const { center } = (q.host.engine.state.data.cells.get(structure)!.obj!.data as Structure).boundary.sphere;
    expect(Math.hypot(center[0], center[1], center[2])).toBeGreaterThan(10);
    const [lo, hi] = first[0]
      .split('/box/')[1]
      .split('?')[0]
      .split('/')
      .map((v) => v.split(',').map(Number));
    for (let i = 0; i < 3; i++) {
      expect(lo[i]).toBeLessThan(center[i]);
      expect(hi[i]).toBeGreaterThan(center[i]);
    }
    // the camera moved (a pending camera, no view): the behavior queries the box around the new target
    expect(
      await q.commands.run('camera.set', { camera: { target: [20, 20, 20], position: [20, 20, 80] } }),
    ).toMatchObject({ ok: true });
    await until(() => boxReads(assets).length > first.length);
    await q.settle({ frames: false });
    const moved = boxReads(assets).at(-1)!;
    expect(moved).not.toBe(first.at(-1));
  });
});

describe("the engine's default camera: its canvas", () => {
  it('follows the frames of a canvas attached after it listens, and of the next one after a detach', async () => {
    const { q } = await make();
    const camera = VolumeStreaming.canvasCamera(q.host.engine);
    let changes = 0;
    const off = camera.listen(() => changes++);
    expect(camera.snapshot()).toBeUndefined();
    expect(changes).toBe(0);
    for (const round of [1, 2]) {
      const standIn = standInCanvasHost();
      const didDraw = standIn.canvas3d.didDraw as unknown as { next(v: number): void };
      await q.attachCanvas(standIn.host);
      const attached = changes;
      didDraw.next(round);
      expect(changes).toBe(attached + 1);
      expect(camera.snapshot()).toBeDefined();
      q.detachCanvas();
      didDraw.next(round + 10);
      expect(changes).toBe(attached + 1);
    }
    off();
  });
});

describe('a stream that goes drops its queue', () => {
  const dataReads = (a: StreamingAssets) => a.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/')).length;
  const behaviorOf = (q: StructPluginInternals) =>
    [...q.host.engine.state.data.cells.values()].find((c) =>
      c.transform.transformer.id.includes('create-volume-streaming-behavior'),
    )!.obj!.data as { unregister(): void };
  /** The behavior's private parts a stream that went must leave alone. */
  type Internals = { cache: { entries: { count: number } }; updateParams(box?: unknown): Promise<void> };

  /** A stream around the selection, one query in flight (its read held): the plugin, its reads, the behavior. */
  async function inFlight(before?: (q: StructPluginInternals) => void) {
    const { q, assets } = await make();
    const structure = await load1cbs(q);
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    await q.settle({ frames: false });
    const engine = q.host.engine;
    const s = engine.state.data.cells.get(structure)!.obj!.data as Structure;
    const all = StructureElement.Loci.all(s);
    before?.(q);
    assets.hold();
    const reads = dataReads(assets);
    engine.managers.structure.focus.setFromLoci(StructureElement.Loci.firstResidue(all));
    await until(() => dataReads(assets) > reads);
    return { q, assets, all, reads, behavior: behaviorOf(q) };
  }

  it('a query in flight and one queued: unregistered, the read is aborted, the queued never reads, settle released', async () => {
    // one in flight (its read held), one queued behind it
    const { q, assets, all, reads, behavior } = await inFlight();
    q.host.engine.managers.structure.focus.setFromLoci(StructureElement.Loci.firstElement(all));
    const pending = await q.settle({ timeoutMs: 20, onTimeout: 'resolve', frames: false });
    expect(pending.pending.map((w) => w.kind)).toContain('streaming');

    const held = assets.signals.at(-1)!;
    expect(held.aborted).toBe(false);
    behavior.unregister();
    // released at once: nothing of the stream holds settle, the held read aborted, the queued one never reads
    expect(held.aborted).toBe(true);
    expect((await q.settle({ frames: false })).settled).toBe(true);
    assets.letGo();
    await q.settle({ frames: false });
    expect(dataReads(assets)).toBe(reads + 1);
  });

  it('a read that ended before the stream went is neither parsed nor kept; its asset let go', async () => {
    // the read ends (its data answered), then the stream goes before the behavior takes the answer
    let read: { dispose(): void } | undefined;
    let behavior: { unregister(): void } | undefined;
    const { q, assets } = await inFlight((q) => {
      const engine = q.host.engine;
      const runTask = engine.runTask.bind(engine);
      vi.spyOn(engine, 'runTask').mockImplementation(async (task, ...rest) => {
        const value = await runTask(task, ...rest);
        const w = value as { data?: unknown; dispose?: () => void } | undefined;
        // the binary read's wrapper: its bytes and its release
        if (behavior && !read && w?.data instanceof Uint8Array && typeof w.dispose === 'function') {
          read = w as { dispose(): void };
          vi.spyOn(read, 'dispose');
          behavior.unregister();
        }
        return value;
      });
    });
    behavior = behaviorOf(q);
    const errors = vi.spyOn(q.host.engine.log, 'error');
    assets.letGo();
    await q.settle({ frames: false });
    expect(read).toBeDefined();
    expect(read!.dispose).toHaveBeenCalled();
    expect(errors.mock.calls.filter(([m]) => String(m).includes('VolumeStreaming'))).toEqual([]);
    expect((behavior as unknown as Internals).cache.entries.count).toBe(0);
  });

  it('a job past the queue when the stream went updates nothing', async () => {
    const { q, assets, reads, behavior } = await inFlight();
    behavior.unregister();
    assets.letGo();
    await q.settle({ frames: false });
    // what a job that passed the queue's check runs next: no update, no read
    await (behavior as unknown as Internals).updateParams(undefined);
    await q.settle({ frames: false });
    expect(dataReads(assets)).toBe(reads + 1);
  });
});

describe('a stream reads as the origin that set it up (never the lane run’s)', () => {
  const dataReads = (a: StreamingAssets) => a.reads.filter((u) => u.startsWith(`${a.server}/x-ray/1cbs/`)).length;
  const focusFirstResidue = (q: StructPluginInternals, structure: string) => {
    const s = q.host.engine.state.data.cells.get(structure)!.obj!.data as Structure;
    q.host.engine.managers.structure.focus.setFromLoci(
      StructureElement.Loci.firstResidue(StructureElement.Loci.all(s)),
    );
  };
  const streamCells = (q: StructPluginInternals) =>
    [...q.host.engine.state.data.cells.values()].filter((c) => c.transform.transformer.id.includes('streaming-info'))
      .length;
  const refused = (q: StructPluginInternals) =>
    q.issues.value.filter((i) => i.code === 'struct.security.location-refused');

  it("a person's stream keeps reading outside any run, and during a link run, by the person's grant", async () => {
    const { q, assets } = await make(Granted);
    const structure = await load1cbs(q);
    expect(await q.api.volume.setStreaming({ structure, view: 'selection' })).toMatchObject({ ok: true });
    // outside any run: a focus moves the box; the read is the person's (a file's would be refused)
    const before = dataReads(assets);
    focusFirstResidue(q, structure);
    await until(() => dataReads(assets) > before);
    expect((await q.settle({ frames: false })).settled).toBe(true);
    // during a link's run: still the person's (another place: the first one's box is held)
    const during = dataReads(assets);
    const link = await q.commands.group(
      'a link',
      async () => {
        const s = q.host.engine.state.data.cells.get(structure)!.obj!.data as Structure;
        const unit = s.units[s.units.length - 1];
        const there = [{ unit, indices: OrderedSet.ofSingleton(0 as StructureElement.UnitIndex) }];
        q.host.engine.managers.structure.focus.setFromLoci(StructureElement.Loci(s, there));
        await until(() => dataReads(assets) > during);
      },
      undefined,
      { origin: 'link' },
    );
    expect(link).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    expect(refused(q)).toEqual([]);
  });

  it("a stream set up by a URL's origin cannot read past that origin's grant", async () => {
    const { q, assets } = await make(Granted);
    const structure = await load1cbs(q);
    const r = await q.commands.run('volume.set-streaming', { structure }, { origin: 'url' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.volume.stream-failed' } });
    // refused before the read: the server never asked
    expect(assets.reads.filter((u) => u.startsWith(Granted))).toEqual([]);
    expect(refused(q).length).toBeGreaterThan(0);
  });

  it('off, an undo and a dispose unbind its reads; the fetch is put back on dispose', async () => {
    const { q, assets } = await make(Granted);
    const structure = await load1cbs(q);
    await q.api.volume.setStreaming({ structure, view: 'selection' });
    // undone: its cells go, its locations no longer the person's (a read there now is judged as no one's: refused)
    expect(await q.commands.run('history.undo')).toMatchObject({ ok: true });
    expect(streamCells(q)).toBe(0);
    const manager = q.host.engine.managers.asset;
    await expect(manager.resolve(Asset.Url(`${Granted}/x-ray/1cbs`), 'json').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    // redone: bound again, the person's
    expect(await q.commands.run('history.redo')).toMatchObject({ ok: true });
    await q.settle({ frames: false });
    expect(streamCells(q)).toBe(1);
    const read = await manager.resolve(Asset.Url(`${Granted}/x-ray/1cbs`), 'json').run();
    read.dispose();
    // off: unbound again
    await q.api.volume.setStreaming({ structure, on: false });
    await expect(manager.resolve(Asset.Url(`${Granted}/x-ray/1cbs`), 'json').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    void assets;
    await q.dispose();
    p = undefined;
    expect(q.host.engine.fetch).toBe(fetchData);
  });
});
