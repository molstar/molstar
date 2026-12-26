/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { BehaviorSubject, State, Subject } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { Representation } from '@molstar/graphics/repr/representation';
import { PluginStateObject } from '@molstar/engine/state/objects';
import type { CanvasHost, CanvasHostCreateOptions } from '@molstar/engine-headless/canvas-host';
import { headlessCanvasHost } from '@molstar/engine-headless/headless-canvas-host';
import { createEngineHost, type EngineHost } from '../host.js';
import { EngineViews } from '../views.js';
import { load1cbs, MinimalParts } from './fixture.js';

/** A canvas host whose canvas records what the engine gives it (a real one: the native GL test below). */
function standInHost(options?: { failAdd?: boolean }) {
  const added: Representation.Any[] = [];
  const removed: Representation.Any[] = [];
  const attribs: Record<string, unknown> = {};
  const created: (CanvasHostCreateOptions | undefined)[] = [];
  let disposed = 0;
  const subject = () => new Subject<never>();
  const resize = { pipe: () => ({ subscribe: () => ({ unsubscribe() {} }) }) };
  const canvas3d = {
    interaction: { click: subject(), drag: subject(), hover: subject() },
    input: { resize, keyDown: subject(), keyUp: subject() },
    xr: { isPresenting: new BehaviorSubject(false), requestFailed: subject() },
    contextChanged: subject(),
    outOfMemory: subject(),
    representationFailed: subject(),
    wake: subject(),
    didDraw: new BehaviorSubject(0),
    isIdle: true,
    add: (r: Representation.Any) => {
      if (options?.failAdd) throw new Error('no GPU memory');
      added.push(r);
    },
    remove: (r: Representation.Any) => removed.push(r),
    setAttribs: (a: object) => Object.assign(attribs, a),
    update: () => {},
    commit: () => {},
    tick: () => {},
    syncVisibility: () => {},
    cancelAnimationFrame: () => {},
    dispose: () => {},
  } as unknown as Canvas3D;
  const host: CanvasHost = {
    kind: 'headless',
    size: new State<readonly [number, number]>([64, 64]).asReadonly,
    async create(options) {
      created.push(options);
      return { canvas3d, context: {} as Canvas3DContext, dispose: () => disposed++ };
    },
  };
  return { host, canvas3d, added, removed, attribs, created, disposed: () => disposed };
}

let host: EngineHost;
let cartoonRef: string;
beforeAll(async () => {
  host = await createEngineHost({ parts: MinimalParts });
  cartoonRef = (await load1cbs(host.engine)).cartoon.ref;
});
afterAll(() => host.dispose());

const cartoonRepr = () => {
  const obj = host.engine.state.data.cells.get(cartoonRef)!.obj;
  if (!PluginStateObject.isRepresentation3D(obj)) throw new Error('not a representation');
  return obj.data.repr;
};

describe('views: attach after load, detach', () => {
  it("attaching after a load gives the engine the scene's representations", async () => {
    const standIn = standInHost();
    const view = await host.views.attach(standIn.host);
    expect(view.id).toBe('main');
    expect(host.views.views.value).toEqual([view]);
    expect(host.engine.canvas3d).toBe(standIn.canvas3d);
    expect(standIn.added).toEqual([cartoonRepr()]);
    // the engine's effects and optional passes (its registry's): without them no post-processing, multi-sampling,
    // WBOIT or DPOIT, volume pass, clip ghost or illumination
    // and what the images of a background are read by
    expect(standIn.created).toEqual([
      {
        effects: host.engine.canvas3dEffects,
        passes: host.engine.canvas3dPasses,
        assets: host.engine.managers.asset,
      },
    ]);
    // a camera somebody placed stays as the picture changes (plugin › Canvas › Camera, A placed camera)
    expect(standIn.attribs).toMatchObject({ keepPlacedCamera: true });
    expect(host.bridge.liveSubscriptions).toBeGreaterThan(0);
    view.dispose();
  });

  it('config.views.max 1: a second view fails struct.view.unsupported', async () => {
    const view = await host.views.attach(standInHost().host);
    const error = await host.views.attach(standInHost().host, { id: 'second' }).catch((e) => e);
    expect(error.code).toBe('struct.view.unsupported');
    // two attaching at once: the second is refused too
    host.views.detach();
    const [a, b] = await Promise.allSettled([
      host.views.attach(standInHost().host),
      host.views.attach(standInHost().host),
    ]);
    expect(a.status).toBe('fulfilled');
    expect(b).toMatchObject({ status: 'rejected', reason: { code: 'struct.view.unsupported' } });
    expect(view.id).toBe('main');
    host.views.detach();
  });

  it('detaching keeps the scene; attaching again makes a new main view that draws it', async () => {
    const first = standInHost();
    const view = await host.views.attach(first.host);
    const subscriptions = host.bridge.liveSubscriptions;
    host.views.detach(view.id);
    expect(host.views.views.value).toEqual([]);
    expect(first.removed).toEqual([cartoonRepr()]);
    expect(first.disposed()).toBe(1);
    expect(host.engine.canvas3d).toBeUndefined();
    expect(host.bridge.liveSubscriptions).toBeLessThan(subscriptions);
    expect(host.engine.state.data.cells.get(cartoonRef)!.status).toBe('ok');
    expect(await host.settle({ frames: true })).toEqual({ settled: true, pending: [] });

    const second = standInHost();
    const again = await host.views.attach(second.host);
    expect(again.id).toBe('main');
    expect(second.added).toEqual([cartoonRepr()]);
    again.dispose();
  });

  it('a host that cannot make its canvas fails struct.view.create-failed, the engine message as detail', async () => {
    const failing: CanvasHost = { ...standInHost().host, create: () => Promise.reject(new Error('no gl')) };
    const error = await host.views.attach(failing).catch((e) => e);
    expect(error).toMatchObject({ code: 'struct.view.create-failed', detail: 'no gl' });
    expect(host.views.views.value).toEqual([]);
    // the failed attach does not count against the limit
    const view = await host.views.attach(standInHost().host);
    view.dispose();
  });
});

describe('views: frames between settles', () => {
  const step = async () => {
    (host.clock as { step(ms: number): void }).step(16);
    await host.loop.lastTick;
  };

  it("the canvas's wake asks the clock for a frame, whose tick commits: no settle needed (a step shown by a click)", async () => {
    const standIn = standInHost();
    let ticks = 0;
    (standIn.canvas3d as { tick: () => void }).tick = () => ticks++;
    const view = await host.views.attach(standIn.host);
    try {
      // the attach's own frame
      await step();
      expect(host.loop.frameRequested).toBe(false);
      const before = ticks;
      // a state update gave the idle canvas work (its representations added, removed): it wakes
      (standIn.canvas3d.wake as unknown as Subject<void>).next();
      expect(host.loop.frameRequested).toBe(true);
      await step();
      expect(ticks).toBe(before + 1);
    } finally {
      view.dispose();
    }
    // detached: a wake of the old canvas asks for nothing
    (standIn.canvas3d.wake as unknown as Subject<void>).next();
    expect(host.loop.frameRequested).toBe(false);
  });

  it('a state animation started wakes the loop as the canvas does', async () => {
    const view = await host.views.attach(standInHost().host);
    try {
      await step();
      expect(host.loop.frameRequested).toBe(false);
      host.engine.behaviors.state.isAnimating.next(true);
      expect(host.loop.frameRequested).toBe(true);
    } finally {
      host.engine.behaviors.state.isAnimating.next(false);
      await step();
      view.dispose();
    }
  });
});

describe('views: a failed attach', () => {
  it('the engine refuses the canvas: struct.view.attach-failed, the canvas disposed, nothing attached', async () => {
    const failing = standInHost({ failAdd: true });
    const error = await host.views.attach(failing.host).catch((e) => e);
    expect(error).toMatchObject({ code: 'struct.view.attach-failed', detail: 'no GPU memory' });
    expect(failing.disposed()).toBe(1);
    expect(host.engine.canvas3d).toBeUndefined();
    expect(host.views.views.value).toEqual([]);
    const view = await host.views.attach(standInHost().host);
    view.dispose();
  });

  it('an id is taken while its view is attaching', async () => {
    const views = new EngineViews(host.engine, host.bridge, host.loop, { max: 2, defaultId: 'main' });
    const [a, b] = await Promise.allSettled([views.attach(standInHost().host), views.attach(standInHost().host)]);
    expect(a.status).toBe('fulfilled');
    expect(b).toMatchObject({ status: 'rejected', reason: { code: 'struct.view.unsupported' } });
    views.dispose();
  });
});

const require = createRequire(import.meta.url);
let gl: typeof import('gl') | undefined;
try {
  gl = require('gl');
  const probe = gl!(1, 1);
  if (!probe) gl = undefined;
  else probe.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  gl = undefined;
}

describe('views: native GL', () => {
  (gl ? it : it.skip)('a headless canvas attached after a load draws it', { tags: ['medium'] }, async () => {
    const view = await host.views.attach(headlessCanvasHost({ width: 64, height: 64, modules: { gl } }));
    expect(await host.settle({ frames: true })).toEqual({ settled: true, pending: [] });
    const renderer = view.canvas.renderer!;
    const { data } = await Task.create('image', (ctx) => renderer.getImageRaw(ctx)).run();
    const background = [data[0], data[1], data[2]];
    let differ = 0;
    for (let i = 0; i < data.length; i += 4) {
      if (data[i] !== background[0] || data[i + 1] !== background[1] || data[i + 2] !== background[2]) differ++;
    }
    expect(differ).toBeGreaterThan(0);
    view.dispose();
  });
});
