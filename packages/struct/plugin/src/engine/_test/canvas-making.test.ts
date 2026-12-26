/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import type { CanvasHost } from '@molstar/engine-headless/canvas-host';
import type { StructPluginInternals } from '../../plugin.js';
import { FullStructPluginSpec } from '../../spec-full.js';
import { testStructPlugin } from '../../testing.js';
import { standInCanvasHost } from '../../testing-canvas.js';

// The canvas's making (plugin › Lifetime): the plugin usable while its canvas is made. What needs it waits, then runs;
// what says it needs none runs at once; one abandoned, or not made, leaves nothing.

let p: StructPluginInternals;
afterEach(() => p?.dispose());

const make = async () =>
  (p = (await testStructPlugin({
    replace: true,
    features: FullStructPluginSpec().features,
    fixtures: ['1crn.cif'],
  })) as StructPluginInternals);

/** A canvas host whose canvas is made when the test says (`done`), or not at all (`fail`). */
function slowHost(size?: readonly [number, number]) {
  const standIn = standInCanvasHost(size);
  let done!: () => void;
  let fail!: (e: Error) => void;
  const gate = new Promise<void>((resolve, reject) => {
    done = resolve;
    fail = reject;
  });
  const disposed = vi.fn();
  const host: CanvasHost = {
    ...standIn.host,
    async create(options) {
      await gate;
      const made = await standIn.host.create(options);
      return { ...made, dispose: () => (disposed(), made.dispose()) };
    },
  };
  return { host, done, fail, disposed, canvas3d: standIn.canvas3d };
}

const load = () => p.api.data.loadUrl({ url: 'fixture:1crn.cif' });
const settled = (r: Promise<unknown>) => {
  let is = false;
  void r.then(() => (is = true));
  return async () => {
    for (let i = 0; i < 20; i++) await Promise.resolve();
    return is;
  };
};

describe('the canvas’s making', () => {
  it('is said (`plugin.canvas`) and waited for by settle; a load goes ahead, its frame waits for the view', async () => {
    await make();
    expect(p.canvas.value).toEqual({ status: 'none' });
    const { host, done } = slowHost();
    const attached = p.attachCanvas(host);
    expect(p.canvas.value.status).toBe('making');
    const said: string[] = [];
    p.canvas.listen((c) => said.push(c.status));
    expect((await load()).ok).toBe(true);
    const pending = await p.settle({ timeoutMs: 0, onTimeout: 'resolve' });
    expect(pending.pending.map((x) => `${x.kind}: ${x.label}`)).toEqual(
      expect.arrayContaining(['canvas: the canvas being made', 'command: camera.frame']),
    );
    const before = p.models.camera.view().value;
    done();
    await attached;
    await p.settle();
    expect(said).toEqual(['ready']);
    // framed on the view, not on the headless size
    expect(p.models.camera.view().value).not.toEqual(before);
    expect(p.models.camera.history().value).toHaveLength(1);
    p.detachCanvas();
    expect(p.canvas.value.status).toBe('none');
  });

  it('a press that needs the view waits for it, asked again then; what needs none runs at once', async () => {
    await make();
    await load();
    const { host, done } = slowHost();
    const attached = p.attachCanvas(host);
    for (const id of ['camera.reset', 'camera.orient', 'export.image'])
      expect(p.commands.describe(id as never)).toMatchObject({ available: true });
    // nothing to go back to: said now, never after a wait
    expect(p.commands.describe('camera.back')).toMatchObject({ available: false, reason: 'No earlier camera' });
    const reset = p.commands.run('camera.reset', {});
    const set = p.commands.run('camera.set', { camera: { position: [0, 0, 77] } });
    const frame = p.commands.run('camera.frame', { target: 'residue 5' });
    const waits = [reset, set, frame].map(settled);
    expect((await p.commands.run('canvas.set', { look: { background: { color: 0x102030 } } })).ok).toBe(true);
    // a focus not framed needs no view
    expect((await p.commands.run('focus.set', { target: 'residue 5', frame: false })).ok).toBe(true);
    expect(await Promise.all(waits.map((w) => w()))).toEqual([false, false, false]);
    done();
    await attached;
    expect([await reset, await set, await frame].map((r) => r.ok)).toEqual([true, true, true]);
    // in the order they were pressed
    expect(p.models.camera.history().value).toHaveLength(3);
    expect(p.models.camera.history().value[2].position[2]).toBeCloseTo(77);
  });

  it('not made: said with its reason, what waited is refused, what works headless runs so; made again, it is there', async () => {
    await make();
    await load();
    const first = slowHost();
    const attached = p.attachCanvas(first.host).catch((e) => e);
    const reset = p.commands.run('camera.reset', {});
    const set = p.commands.run('camera.set', { camera: { position: [0, 0, 55] } });
    first.fail(new Error('no WebGL'));
    expect(await attached).toMatchObject({ code: 'struct.view.create-failed' });
    expect(p.canvas.value).toMatchObject({ status: 'failed', error: { detail: 'no WebGL' } });
    expect(await reset).toMatchObject({ ok: false, detail: { code: 'struct.view.none' } });
    expect((await set).ok).toBe(true);
    expect(p.commands.describe('camera.reset')).toMatchObject({ available: false, reason: 'No view is attached' });
    await p.settle();
    const again = standInCanvasHost();
    await p.attachCanvas(again.host);
    expect(p.canvas.value).toEqual({ status: 'ready' });
    expect(p.models.camera.view().value.position[2]).toBeCloseTo(55);
  });

  it('a press cancelled while it waits ends so; the rest goes on', async () => {
    await make();
    await load();
    const { host, done } = slowHost();
    const attached = p.attachCanvas(host);
    const stop = new AbortController();
    const reset = p.commands.run('camera.reset', {}, { signal: stop.signal });
    await Promise.resolve();
    stop.abort();
    expect(await reset).toMatchObject({ ok: false, code: 'aborted' });
    done();
    await attached;
  });

  it('detached while it is made: abandoned, its canvas disposed, another attached at once; a dispose does the same', async () => {
    await make();
    const first = slowHost();
    const attached = p.attachCanvas(first.host).catch((e) => e);
    p.detachCanvas('main');
    expect(p.canvas.value.status).toBe('none');
    const second = slowHost();
    const other = p.attachCanvas(second.host);
    second.done();
    await other;
    first.done();
    expect(await attached).toMatchObject({ code: 'aborted' });
    expect(first.disposed).toHaveBeenCalledOnce();
    expect(p.canvas.value.status).toBe('ready');
    expect(p.views.value).toHaveLength(1);

    p.detachCanvas();
    const third = slowHost();
    const last = p.attachCanvas(third.host).catch((e) => e);
    await p.dispose();
    third.done();
    expect(await last).toMatchObject({ code: 'struct.plugin.disposed' });
    expect(third.disposed).toHaveBeenCalledOnce();
  });
});

describe('a MolViewSpec’s camera and canvas', () => {
  const mvs = () =>
    JSON.stringify({
      metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
      root: {
        kind: 'root',
        children: [
          {
            kind: 'download',
            params: { url: 'fixture:1crn.cif' },
            children: [
              {
                kind: 'parse',
                params: { format: 'mmcif' },
                children: [
                  {
                    kind: 'structure',
                    params: { type: 'model' },
                    children: [
                      {
                        kind: 'component',
                        params: { selector: 'polymer' },
                        children: [
                          { kind: 'representation', params: { type: 'cartoon' } },
                          { kind: 'focus', params: { direction: [1, 0, 0], up: [0, 0, 1] } },
                        ],
                      },
                    ],
                  },
                ],
              },
            ],
          },
          { kind: 'canvas', params: { background_color: '#102030' } },
        ],
      },
    });

  it('is the view’s, whether the canvas is being made or attached after a headless load', async () => {
    const seen: unknown[] = [];
    for (const when of ['making', 'after'] as const) {
      await make();
      const { host, done } = slowHost([900, 300]);
      const attached = when === 'making' ? p.attachCanvas(host) : undefined;
      const loaded = p.api.data.loadMvs({ data: mvs() });
      if (attached) expect(await settled(loaded)()).toBe(false);
      else {
        expect(await loaded).toMatchObject({ ok: true });
        // the look is the document's before any view
        expect(p.models.canvas.committedLook().value.background.color).toBe(0x102030);
      }
      done();
      await (attached ?? p.attachCanvas(host));
      expect(await loaded).toMatchObject({ ok: true });
      await p.settle();
      const { position, target } = p.host.engine.canvas3d!.camera.getSnapshot();
      expect(position[0]).toBeLessThan(target[0]);
      expect(position[1]).toBeCloseTo(target[1]);
      expect(p.models.canvas.committedLook().value.background.color).toBe(0x102030);
      seen.push({ position: [...position].map((x) => x.toFixed(3)), target: [...target].map((x) => x.toFixed(3)) });
      await p.dispose();
    }
    expect(seen[1]).toEqual(seen[0]);
  });
});
