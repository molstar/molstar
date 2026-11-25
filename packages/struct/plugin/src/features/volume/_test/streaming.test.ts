/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import { manualClock } from '../../../engine/ports.js';
import type { LoadResult } from '../../../load/types.js';
import { createStructPlugin, type StructPluginInternals } from '../../../plugin.js';
import { MinimalStructPluginSpec } from '../../../spec.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { Volume } from '../index.js';
import { densityHeader } from './fixtures.js';

// Density streaming on fixture reads only (plugin › Volumes › Streaming): the density server is `fixture:ds`, its
// header and data answered here; the data read held until the test lets it go, so `settle` is seen waiting for it.

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

/** Reads by URL: the structure from the fixtures, the server's header, its data held at `gate`. */
class StreamingAssets extends DefaultAssetManager {
  readonly reads: string[] = [];
  #open: () => void = () => {};
  gate = Promise.resolve();
  header = true;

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
    if (url === 'fixture:ds/x-ray/1cbs') {
      if (!this.header)
        return Task.create(`Read ${url}`, async () => {
          throw new Error('404: no such entry');
        });
      return super.resolve(file('header.json', JSON.stringify(densityHeader())), type, options);
    }
    if (url.startsWith('fixture:ds/x-ray/1cbs/')) {
      // the data: held until released (not a density-server file: its parse fails and is logged)
      return Task.create(`Read ${url}`, async (ctx) => {
        await this.gate;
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
  for (let i = 0; i < tries && !ready(); i++) await new Promise((r) => setTimeout(r, 1));
  expect(ready()).toBe(true);
}

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make(server: string | null = 'fixture:ds') {
  const assets = new StreamingAssets();
  const spec = MinimalStructPluginSpec();
  p = (await createStructPlugin(
    {
      features: [...spec.features, Volume],
      config: { security: { host: 'test' }, volume: { streaming: { server } } },
    },
    { assets: () => ({ manager: assets }), clock: manualClock() },
  )) as StructPluginInternals;
  // the streaming behavior follows the canvas's frames (an rxjs stream, the engine's own kind: made from one of its
  // subjects' constructor, rxjs being the bridge's only): a stand-in canvas, no GPU
  const canvas3d = standInCanvasHost().canvas3d as unknown as { didDraw: unknown };
  const Subject = (p.host.engine.behaviors.state.isAnimating as object).constructor as new (v: number) => unknown;
  canvas3d.didDraw = new Subject(0);
  (p.host.engine as { canvas3d?: unknown }).canvas3d = canvas3d;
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
