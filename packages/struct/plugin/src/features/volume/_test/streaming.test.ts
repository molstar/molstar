/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import { manualClock } from '../../../engine/ports.js';
import type { LoadResult } from '../../../load/types.js';
import { createStructPlugin, type StructPluginInternals } from '../../../plugin.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';
import { VolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/behavior';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { Volume } from '../index.js';
import { Focus } from '../../focus/index.js';
import { Selection } from '../../selection/index.js';
import { Move } from '../../move/index.js';
import { Shape } from '../../shape/index.js';
import { Tools } from '../../tools/index.js';
import type { StructFeature } from '../../../spec.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { fetchData } from '@molstar/core/util/data-source';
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
      // the data: held until released (not a density-server file: its parse fails and is logged); as a network read,
      // it ends when its signal aborts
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
        return super.resolve(file('data.bcif', new Uint8Array(16)), type, options).runInContext(ctx);
      });
    }
    return Task.create(`Read ${url}`, async () => {
      throw new Error(`Not a fixture: ${url}`);
    });
  }
}

/** Until `ready()`, a macrotask at a time (the reads start inside the engine's tasks). */
async function until(ready: () => boolean, tries = 200) {
  await vi.waitFor(
    () => {
      if (!ready()) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  expect(ready()).toBe(true);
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
      details: ['1 [ 100³ cells ]'],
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
    await new Promise((r) => setTimeout(r, 0)); // a negative has no condition: one turn runs what was queued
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
    // during a link's run: still the person's
    const during = dataReads(assets);
    await q.commands.group(
      'a link',
      async () => {
        q.host.engine.managers.structure.focus.clear();
        focusFirstResidue(q, structure);
        await until(() => dataReads(assets) > during);
      },
      undefined,
      { origin: 'link' },
    );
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
