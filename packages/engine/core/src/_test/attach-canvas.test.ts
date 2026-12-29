/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @vitest-environment jsdom

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { BehaviorSubject, Subject } from 'rxjs';
import { describe, expect, it } from 'vitest';
import { type Canvas3D, Canvas3DContext, DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { Representation } from '@molstar/graphics/repr/representation';
import { PluginConfig } from '@molstar/engine/config';
import { PluginContext } from '@molstar/engine/context';
import { Cartoon } from '@molstar/engine/registry/structure/cartoon';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { Mmcif } from '@molstar/engine/state/formats/trajectory/mmcif';

// Attaching a canvas after a load, detaching it keeping the scene (`attachCanvas3d`, `detachCanvas3d`), on a canvas
// stand-in that records what it is given (a real one draws in the native GL suite: the headless plugin's attach test).

function canvasStandIn(options?: { failAdd?: boolean; dom?: boolean }) {
  const frames: unknown[] = [];
  const tracked: Promise<unknown>[] = [];
  const added: Representation.Any[] = [];
  const removed: Representation.Any[] = [];
  const updated: Representation.Any[] = [];
  const streams = {
    click: new Subject<never>(),
    drag: new Subject<never>(),
    hover: new Subject<never>(),
    resize: new Subject<never>(),
    keyDown: new Subject<never>(),
    keyUp: new Subject<never>(),
    isPresenting: new BehaviorSubject(false),
    requestFailed: new Subject<string>(),
    contextChanged: new Subject<never>(),
    outOfMemory: new Subject<string>(),
    representationFailed: new Subject<never>(),
    wake: new Subject<void>(),
  };
  const canvas3d = {
    interaction: { click: streams.click, drag: streams.drag, hover: streams.hover },
    input: { resize: streams.resize, keyDown: streams.keyDown, keyUp: streams.keyUp },
    xr: { isPresenting: streams.isPresenting, requestFailed: streams.requestFailed },
    contextChanged: streams.contextChanged,
    outOfMemory: streams.outOfMemory,
    representationFailed: streams.representationFailed,
    wake: streams.wake,
    isIdle: true,
    graphics: {
      capabilities: {},
      isProgramSupported: () => false,
      resources: {
        limits: { maxRenderbufferSize: 4096, maxTextureSize: 4096, maxDrawBuffers: 8 },
        ownsTexture: () => true,
        pending: { track: (p: Promise<unknown>) => tracked.push(p) },
      },
    },
    // the screenshot helper reads the light mode (`PluginContext.lightMode`) of the canvas's props and its context's
    props: { ...DefaultCanvas3DParams, camera: {} },
    camera: { viewport: { width: 64, height: 64 } },
    add: (r: Representation.Any) => {
      if (options?.failAdd) throw new Error('no GPU memory');
      added.push(r);
    },
    remove: (r: Representation.Any) => removed.push(r),
    update: (r: Representation.Any) => updated.push(r),
    commit: () => {},
    syncVisibility: () => {},
    requestResize: () => {},
    cancelAnimationFrame: () => {},
    requestAnimationFrame: (fn: unknown) => frames.push(fn),
    resume: () => {},
    resetTime: () => {},
    dispose: () => {},
  } as unknown as Canvas3D;
  const observed = () => Object.values(streams).filter((s) => s.observed).length;
  const context = {
    dispose: () => {},
    canvas: options?.dom ? {} : undefined,
    props: { ...Canvas3DContext.DefaultProps },
  } as unknown as Canvas3DContext;
  return { canvas3d, context, added, removed, updated, observed, wake: streams.wake, frames, tracked };
}

async function loadedPlugin() {
  const plugin = new PluginContext({ registry: [Mmcif, Cartoon], behaviors: [] });
  await plugin.init();
  const cif = readFileSync(path.join(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const data = await plugin.builders.data.rawData({ data: cif });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const polymer = await plugin.builders.structure.tryCreateComponentStatic(structure, 'polymer');
  const cartoon = await plugin.builders.structure.representation.addRepresentation(polymer!, { type: 'cartoon' });
  return { plugin, structure, cartoon };
}

const reprOf = (plugin: PluginContext, ref: string) => {
  const obj = plugin.state.data.cells.get(ref)!.obj;
  if (!PluginStateObject.isRepresentation3D(obj)) throw new Error('not a representation');
  return obj.data.repr;
};

describe('attachCanvas3d after a load', () => {
  it('adds the representations that exist, their visibility kept', async () => {
    const { plugin, cartoon } = await loadedPlugin();
    plugin.state.data.updateCellState(cartoon.ref, { isHidden: true });
    expect(plugin.canvas3d).toBeUndefined();

    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    const repr = reprOf(plugin, cartoon.ref);
    expect(canvas.added).toEqual([repr]);
    expect(repr.state.visible).toBe(false);
    expect(repr.state.syncManually).toBe(true);
    expect(plugin.canvas3d).toBe(canvas.canvas3d);
    await plugin.canvas3dInitialized;
    // updated for the canvas's context and added again: with what is made for drawing alone
    expect(canvas.tracked.length).toBe(1);
    await Promise.all(canvas.tracked);
    expect(canvas.added).toEqual([repr, repr]);
    plugin.dispose();
  });

  it('updates a representation being made as the canvas is attached: made without its context', async () => {
    const { plugin, structure, cartoon } = await loadedPlugin();
    const canvas = canvasStandIn();
    const provider = plugin.representation.structure.registry.get('cartoon') as { factory: any };
    const { factory } = provider;
    let made: Representation.Any | undefined;
    provider.factory = (...args: unknown[]) => {
      const repr = factory(...args);
      if (!made) queueMicrotask(() => plugin.attachCanvas3d(canvas.canvas3d, canvas.context));
      made ??= repr;
      return repr;
    };
    try {
      await plugin.builders.structure.representation.addRepresentation(structure, { type: 'cartoon' });
      await Promise.all(canvas.tracked);
      expect(canvas.tracked.length).toBe(2);
      const levels = (r: Representation.Any) =>
        r.renderObjects.map((o) => (o.values as any).lodLevels.ref.value.length);
      expect(levels(reprOf(plugin, cartoon.ref))[0]).toBeGreaterThan(1);
      expect(levels(made!)[0]).toBeGreaterThan(1);
      expect(canvas.added.filter((r) => r === made).length).toBe(2);
    } finally {
      provider.factory = factory;
      plugin.dispose();
    }
  });

  it('adds what is made after it (the sync behavior), and refuses a second canvas', async () => {
    const plugin = new PluginContext({ registry: [Mmcif, Cartoon], behaviors: [] });
    await plugin.init();
    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    expect(canvas.added).toEqual([]);
    expect(() => plugin.attachCanvas3d(canvasStandIn().canvas3d, canvas.context)).toThrow(/already attached/);
    plugin.dispose();
  });
});

describe('detachCanvas3d', () => {
  it('keeps the scene: representations removed from the canvas, not destroyed, its streams no longer followed', async () => {
    const { plugin, cartoon } = await loadedPlugin();
    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    expect(canvas.observed()).toBeGreaterThan(0);

    const repr = reprOf(plugin, cartoon.ref);
    const detached = plugin.detachCanvas3d();
    expect(detached).toEqual({ canvas3d: canvas.canvas3d, canvas3dContext: canvas.context });
    expect(canvas.removed).toEqual([repr]);
    expect(canvas.observed()).toBe(0);
    expect(plugin.canvas3d).toBeUndefined();
    expect(plugin.canvas3dContext).toBeUndefined();
    expect(plugin.state.data.cells.get(cartoon.ref)!.status).toBe('ok');
    expect(reprOf(plugin, cartoon.ref)).toBe(repr);
    expect(repr.renderObjects.length).toBeGreaterThan(0);
    expect(plugin.detachCanvas3d()).toBeUndefined();

    // attaching again draws the scene
    const again = canvasStandIn();
    plugin.attachCanvas3d(again.canvas3d, again.context);
    expect(again.added).toEqual([repr]);
    plugin.dispose();
    expect(again.observed()).toBe(0);
  });
});

describe('attaching again after a detach', () => {
  it("tells each attached canvas, and the loop follows the new canvas's wake", async () => {
    const plugin = new PluginContext({ behaviors: [], config: [[PluginConfig.General.PauseLoopWhenIdle, true]] });
    await plugin.init();
    const told: (Canvas3D | undefined)[] = [];
    plugin.behaviors.canvas3d.attached.subscribe((c) => told.push(c));

    const first = canvasStandIn();
    plugin.attachCanvas3d(first.canvas3d, first.context);
    plugin.animationLoop.start();
    expect(first.wake.observed).toBe(true);
    plugin.detachCanvas3d();
    expect(first.wake.observed).toBe(false);

    const second = canvasStandIn();
    plugin.attachCanvas3d(second.canvas3d, second.context);
    plugin.animationLoop.start();
    expect(second.wake.observed).toBe(true);
    // asleep, the new canvas's wake asks it for the next frame
    (plugin.animationLoop as unknown as { sleeping: boolean }).sleeping = true;
    const before = second.frames.length;
    second.wake.next();
    expect(second.frames.length).toBe(before + 1);
    expect(told).toEqual([undefined, first.canvas3d, undefined, second.canvas3d]);
    plugin.dispose();
  });

  it('a failed attach leaves nothing half attached', async () => {
    const { plugin } = await loadedPlugin();
    const failing = canvasStandIn({ failAdd: true });
    expect(() => plugin.attachCanvas3d(failing.canvas3d, failing.context)).toThrow('no GPU memory');
    expect(plugin.canvas3d).toBeUndefined();
    expect(plugin.canvas3dContext).toBeUndefined();
    expect(failing.observed()).toBe(0);
    const ok = canvasStandIn();
    plugin.attachCanvas3d(ok.canvas3d, ok.context);
    expect(ok.added.length).toBe(1);
    plugin.dispose();
  });

  it('a DOM context gets the viewport screenshot helper, made again on each attach', async () => {
    const plugin = new PluginContext({ behaviors: [] });
    await plugin.init();
    const headless = canvasStandIn();
    plugin.attachCanvas3d(headless.canvas3d, headless.context);
    expect(plugin.helpers.viewportScreenshot).toBeUndefined();
    plugin.detachCanvas3d();
    const dom = canvasStandIn({ dom: true });
    plugin.attachCanvas3d(dom.canvas3d, dom.context);
    const helper = plugin.helpers.viewportScreenshot;
    expect(helper).toBeDefined();
    plugin.detachCanvas3d();
    expect(plugin.helpers.viewportScreenshot).toBeUndefined();
    const again = canvasStandIn({ dom: true });
    plugin.attachCanvas3d(again.canvas3d, again.context);
    expect(plugin.helpers.viewportScreenshot).toBeDefined();
    expect(plugin.helpers.viewportScreenshot).not.toBe(helper);
    plugin.dispose();
  });
});
