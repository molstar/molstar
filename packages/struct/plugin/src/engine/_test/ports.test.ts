/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { headlessCanvasHost } from '@molstar/engine-headless/headless-canvas-host';
import { EngineLoop } from '../loop.js';
import { assetsPort, bytesFileSink, manualClock, memoryStorage } from '../ports.js';
import { composeEngineSpec, createEngine } from '../spec.js';
import { MinimalParts } from './fixture.js';

describe('the Node-safe ports', () => {
  it('assets: a DefaultAssetManager per plugin, disposed with it, wrapped by the read seam', async () => {
    const port = assetsPort();
    const a = port();
    const b = port();
    expect(a.manager).toBeInstanceOf(DefaultAssetManager);
    expect(a.manager).not.toBe(b.manager);
    expect(a.disposeWithPlugin).toBe(true);

    // a file read in Node, no network
    const file = Asset.File(new File(['data_1cbs'], '1cbs.cif'));
    const read = await a.manager.resolve(file, 'string').run();
    expect(read.data).toBe('data_1cbs');

    // the seam wraps the manager every read goes through; a host's shared manager stays the host's
    const shared = new DefaultAssetManager();
    const seen: AssetManager[] = [];
    const wrapped = assetsPort(
      () => ({ manager: shared, disposeWithPlugin: false }),
      (m) => {
        seen.push(m);
        return m;
      },
    )();
    expect(seen).toEqual([shared]);
    expect(wrapped).toEqual({ manager: shared, disposeWithPlugin: false });
  });

  it("assets: the engine reads through the port's manager", async () => {
    const shared = new DefaultAssetManager();
    const engine = await createEngine(
      composeEngineSpec(MinimalParts, {
        assetManager: assetsPort(() => ({ manager: shared, disposeWithPlugin: false })),
      }).spec,
    );
    expect(engine.managers.asset).toBe(shared);
    const dispose = vi.spyOn(shared, 'dispose');
    engine.dispose();
    expect(dispose).not.toHaveBeenCalled();
  });

  it('storage: in memory for the run, values copied in and out', async () => {
    const storage = memoryStorage();
    const value = { theme: 'dark', panes: [1, 2] };
    await storage.set('struct/settings/v1', value);
    value.panes.push(3);
    expect(await storage.get('struct/settings/v1')).toEqual({ theme: 'dark', panes: [1, 2] });
    expect(storage.readSync?.('struct/settings/v1')).toEqual({ theme: 'dark', panes: [1, 2] });
    await storage.set('struct/layout/v1', 1);
    await storage.set('other/x', 1);
    expect(await storage.keys('struct/')).toEqual(['struct/layout/v1', 'struct/settings/v1']);
    expect((await storage.estimate!('struct/')).bytes).toBeGreaterThan(0);
    await storage.remove('struct/layout/v1');
    expect(await storage.get('struct/layout/v1')).toBeUndefined();
  });

  it('files: saving returns the bytes and writes nothing', async () => {
    const files = bytesFileSink();
    const bytes = new Uint8Array([1, 2, 3]);
    expect(await files.save({ name: 'scene.molsx', bytes })).toEqual({ name: 'scene.molsx', bytes });
    expect(files.saved.map((f) => f.name)).toEqual(['scene.molsx']);
  });

  it('clock: frames run when stepped, at the stepped frame time, once each', () => {
    const clock = manualClock();
    const times: number[] = [];
    clock.requestFrame((t) => times.push(t));
    const cancel = clock.requestFrame((t) => times.push(-t));
    cancel();
    expect(clock.pendingFrames).toBe(1);
    clock.step(16);
    clock.step(16);
    expect(times).toEqual([16]);
    // a frame asked for in a frame runs at the next step
    clock.requestFrame(() => clock.requestFrame((t) => times.push(t)));
    clock.step(10);
    expect(times).toEqual([16]);
    clock.step(10);
    expect(times).toEqual([16, 52]);
    expect(typeof clock.now()).toBe('number');
  });

  it("clock: drives the engine's loop through tick", async () => {
    const engine = await createEngine(composeEngineSpec(MinimalParts).spec);
    const clock = manualClock();
    const loop = new EngineLoop(engine, clock);
    const tick = vi.spyOn(engine.animationLoop, 'tick');
    loop.requestFrame();
    loop.requestFrame();
    expect(loop.frameRequested).toBe(true);
    expect(tick).not.toHaveBeenCalled();
    clock.step(20);
    expect(tick).toHaveBeenCalledTimes(1);
    expect(tick).toHaveBeenCalledWith(20, { isSynchronous: true, mayWait: false });
    await loop.lastTick;
    // no canvas, no animation: no next frame asked for
    expect(loop.frameRequested).toBe(false);
    loop.dispose();

    // a page's clock: a frame may wait for the GPU, which on a manual one would differ from run to run
    const frames: ((time: number) => void)[] = [];
    const page = new EngineLoop(engine, { now: () => 0, requestFrame: (fn) => (frames.push(fn), () => {}) });
    page.requestFrame();
    frames[0](40);
    expect(tick).toHaveBeenLastCalledWith(40, { isSynchronous: true, mayWait: true });
    await page.lastTick;
    page.dispose();
    engine.dispose();
  });

  it('canvas: headlessCanvasHost on request, loading nothing until a view is attached', async () => {
    const host = headlessCanvasHost({ width: 32, height: 16 });
    expect(host.kind).toBe('headless');
    expect(host.size.value).toEqual([32, 16]);
    // with modules that cannot make a context, creating rejects (the real one needs the native `gl`)
    await expect(headlessCanvasHost({ modules: { gl: (() => null) as never } }).create()).rejects.toThrow();
  });
});
