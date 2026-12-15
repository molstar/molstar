/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { statusBridge } from '../status.js';
import { contentBox } from '@molstar/struct-plugin/features/export/render';
import { ExportImageModel, type ExportPorts } from '../views/export/export-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// The Image section's preview over a view (viewer › Export › Image; EC-195): the plugin's export model holds the
// request, its plan and the preview's state; a stand-in view renders through the one image path with no GPU.

let plugin: StructPlugin;
let fake: ReturnType<typeof fakeImagePass>;
let standIn: ReturnType<typeof standInCanvasHost>;
let release: () => void = () => {};
const saved: StructFile[] = [];
const ports: ExportPorts = { save: (f) => void saved.push(f) };

beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  // a pass a test can hold (`hold`): each render waits for the gate open at the time
  let gate: Promise<void> = Promise.resolve();
  fake = fakeImagePass({
    get hold() {
      return gate;
    },
  } as never);
  standIn = withImagePass(standInCanvasHost([320, 200]), fake);
  await plugin.attachCanvas(standIn.host);
  holdNext = () => {
    gate = new Promise((r) => (release = r));
  };
  openGate = () => {
    release();
    gate = Promise.resolve();
  };
});
afterAll(() => plugin.dispose());
let holdNext: () => void;
let openGate: () => void;

const exp = () => plugin.models.export;

describe('the view’s plan and preview are the plugin’s export model’s (EC-195)', () => {
  it('a change that arrives mid-render is rendered after it (a pending flag), and settles', async () => {
    const m = new ExportImageModel(plugin, ports);
    const calls = fake.calls.length;
    holdNext();
    const first = m.renderPreview();
    await until(() => expect(m.preview.value).toBe('rendering'));
    // the person picks HD while the viewport's preview renders
    m.form.set('resolution', 'hd');
    const again = m.renderPreview();
    openGate();
    await Promise.all([first, again]);
    expect(fake.calls.slice(calls).map((c) => [c.width, c.height])).toEqual([
      [320, 200],
      [320, 180],
    ]);
    expect(m.previewImage.value).toMatchObject({ width: 320, height: 180 });
    expect(m.preview.value).toBe('settled');
    m.dispose();
  });

  it('an edit is `models.export.edit`; the plan follows a resize of the view', async () => {
    const m = new ExportImageModel(plugin, ports);
    m.autoCrop.set(false);
    m.form.set('format', 'webp');
    expect(exp().request.value).toMatchObject({ size: 'viewport', format: 'webp', output: 'image' });
    expect(m.output.value).toBe('320 × 200 px · WebP');
    standIn.size.set([640, 400]);
    expect(exp().plan.value).toMatchObject({ width: 640, height: 400 });
    expect(m.output.value).toBe('640 × 400 px · WebP');
    standIn.size.set([320, 200]);
    m.dispose();
  });

  it("Auto-crop's box keeps a margin around what is drawn (`config.export.crop.autoMargin`), inside the frame", async () => {
    const m = new ExportImageModel(plugin, ports);
    m.autoCrop.set(true);
    await m.renderPreview();
    const box = m.autoBox.value!;
    const img = m.previewImage.value!;
    // what the model reads the picture as: its background, transparent or not (`PreviewImage.transparent`)
    const background = plugin.models.canvas.look('main').value.background.color;
    const tight = contentBox(img.data, img.width, img.height, background, img.transparent);
    const margin = plugin.config.export.crop.autoMargin;
    expect(margin).toBeGreaterThan(0);
    // wider than what is drawn by the margin on each side, never past the frame
    expect(box.x * img.width).toBeLessThan(tight.x);
    expect(box.width * img.width).toBeGreaterThanOrEqual(tight.width * (1 + 2 * margin));
    expect(box.x).toBeGreaterThanOrEqual(0);
    expect(box.x + box.width).toBeLessThanOrEqual(1);
    m.dispose();
  });

  it('a look change makes a settled preview stale; Auto-crop claims its box only once settled again', async () => {
    const m = new ExportImageModel(plugin, ports);
    m.autoCrop.set(true);
    await m.renderPreview();
    expect(m.preview.value).toBe('settled');
    // the fake pass draws a disc in the middle: its box, a quarter-size radius
    const box = m.autoBox.value!;
    expect(box.x).toBeGreaterThan(0.2);
    expect(box.width).toBeLessThan(0.6);
    await plugin.commands.run('canvas.set', { look: { background: { color: 0x102030 } } } as never);
    expect(m.preview.value).toBe('stale');
    expect(m.autoBox.value).toBeUndefined();
    await m.renderPreview();
    expect(m.preview.value).toBe('settled');
    expect(m.autoBox.value).toEqual(box);
    m.dispose();
  });

  it('Download with Auto-crop waits for the preview to settle, then renders; past `maxWaitMs` it renders anyway', async () => {
    const m = new ExportImageModel(plugin, ports, { maxWaitMs: 5000 });
    m.autoCrop.set(true);
    m.form.set('resolution', 'hd');
    expect(m.preview.value).not.toBe('settled');
    holdNext();
    const calls = fake.calls.length;
    saved.length = 0;
    const done = m.download();
    // the preview's render runs first (held); nothing is saved meanwhile
    await until(() => expect(m.preview.value).toBe('rendering'));
    expect(saved).toEqual([]);
    openGate();
    expect(await done).toBe('Saved molstar-image.png');
    expect(fake.calls.slice(calls).map((c) => [c.width, c.height])).toEqual([
      [320, 180],
      [1280, 720],
    ]);
    // a preview that does not settle in time: the wait ends (false) and Download goes on; the render crops itself
    const quick = new ExportImageModel(plugin, ports, { maxWaitMs: 20 });
    quick.autoCrop.set(true);
    quick.form.set('resolution', 'full-hd');
    holdNext();
    expect(await quick.settled()).toBe(false);
    expect(quick.preview.value).toBe('rendering');
    openGate();
    expect(await quick.settled()).toBe(true);
    m.dispose();
    quick.dispose();
  });
});

describe('a quiet preview: an option’s change is no person’s task (viewer › Export › Image)', () => {
  it('toggling Transparent three times posts nothing, lists no task, holds nothing; Download reports', async () => {
    const due: (() => void)[] = [];
    const timers = { setTimeout: (f: () => void) => due.push(f), clearTimeout: () => {} };
    const bridge = statusBridge(plugin, { timers });
    const m = new ExportImageModel(plugin, ports);
    const tasks: unknown[] = [];
    const busy: unknown[] = [];
    const subs = [
      plugin.models.tasks.list.subscribe((l) => l.length && tasks.push(...l)),
      bridge.busy.subscribe((b) => b && busy.push(b)),
    ];
    for (const on of [true, false, true]) {
      m.form.set('transparent', on);
      await m.renderPreview();
      // past every wait: a task would show now
      for (const f of due.splice(0)) f();
      expect(m.preview.value).toBe('settled');
    }
    expect(bridge.status.current.value).toBeUndefined();
    expect(bridge.status.tasks.value).toEqual([]);
    expect(tasks).toEqual([]);
    expect(busy).toEqual([]);
    // Download is the person's: its run reports
    m.autoCrop.set(false);
    expect(await m.download()).toBe('Saved molstar-image.png');
    expect(bridge.status.current.value?.text).toBe('320 × 200');
    expect(tasks.length).toBeGreaterThan(0);
    for (const s of subs) s.unsubscribe();
    m.dispose();
    bridge.dispose();
  });
});

describe('the preview lives only while Export › Image is shown (viewer › Export › Image)', () => {
  // a render that must not happen has no event to wait on: past the debounce (5 ms) eight times over, as the negatives need
  const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
  it('watched: one render; paused: a color, a look, a camera change run no `export.image`; resumed: one render', async () => {
    const m = new ExportImageModel(plugin, ports, { debounceMs: 5 });
    const runs: string[] = [];
    const sub = plugin.events.command.subscribe((e) => e.id === 'export.image' && runs.push(e.id));
    // what the preview follows while watched: the look, the camera, the plan; each subscription seen and its release
    const followed = [
      plugin.models.canvas.look('main'),
      (plugin.models as unknown as { camera: { view(id: string): object } }).camera.view('main'),
      plugin.models.export.plan,
    ] as unknown as { subscribe(f: (v: unknown) => void): { unsubscribe(): void } }[];
    const live = new Set<object>();
    const spies = followed.map((state) => {
      const original = state.subscribe.bind(state);
      return vi.spyOn(state, 'subscribe').mockImplementation((f) => {
        const s = original(f);
        const token = {};
        live.add(token);
        return {
          unsubscribe: () => {
            live.delete(token);
            s.unsubscribe();
          },
        };
      });
    });
    let stop = m.watch();
    expect(live.size).toBe(3);
    await until(() => runs.length === 1 && m.preview.value === 'settled');
    await plugin.settle();
    expect(runs).toHaveLength(1);
    stop();
    // released: nothing of the preview's still follows them
    expect(live.size).toBe(0);
    runs.length = 0;
    const calls = fake.calls.length;
    const shown = m.previewImage.value;
    expect(
      (await plugin.commands.run('representation.color', { target: 'polymer', color: '#ff8800' } as never)).ok,
    ).toBe(true);
    await plugin.commands.run('canvas.set', { look: { background: { color: 0x203040 } } } as never);
    await plugin.commands.run('camera.reset', {} as never);
    await wait(40);
    await plugin.settle();
    expect(runs).toEqual([]);
    // nothing rendered while hidden: no pass call, the picture the same, no render in flight
    expect(fake.calls.length).toBe(calls);
    expect(m.previewImage.value).toBe(shown);
    expect(m.preview.value).not.toBe('rendering');
    // shown again: what changed meanwhile, once
    stop = m.watch();
    await until(() => runs.length === 1 && m.preview.value === 'settled');
    await plugin.settle();
    expect(runs).toHaveLength(1);
    expect(m.preview.value).toBe('settled');
    stop();
    expect(live.size).toBe(0);
    for (const spy of spies) spy.mockRestore();
    sub.unsubscribe();
    m.dispose();
  });

  it('paused while a task holds the app (a video on the shared pass): stale, no `export.image`; rendered after it', async () => {
    const m = new ExportImageModel(plugin, ports, { debounceMs: 5 });
    const stop = m.watch();
    await wait(40);
    await plugin.settle();
    const runs: string[] = [];
    const sub = plugin.events.command.subscribe((e) => e.id === 'export.image' && runs.push(e.id));
    let done: (() => void) | undefined;
    const task = plugin.runTask('A video', () => new Promise<void>((r) => (done = r)), { holds: true });
    // the task's work starts once its runner is loaded (a dynamic import: slow the first time in a worker)
    await until(() => done !== undefined);
    await plugin.commands.run('camera.reset', {} as never);
    await until(() => m.preview.value === 'stale');
    await wait(40);
    expect(runs).toEqual([]);
    expect(m.preview.value).toBe('stale');
    done!();
    await task;
    await until(() => runs.length === 1 && m.preview.value === 'settled');
    await plugin.settle();
    expect(runs).toHaveLength(1);
    expect(m.preview.value).toBe('settled');
    stop();
    sub.unsubscribe();
    m.dispose();
  });

  it('the first preview starts when the section is shown, not after the debounce', async () => {
    // a debounce no test waits for: only the first render may come at once
    const m = new ExportImageModel(plugin, ports, { debounceMs: 60_000 });
    const runs: string[] = [];
    const sub = plugin.events.command.subscribe((e) => e.id === 'export.image' && runs.push(e.id));
    const stop = m.watch();
    expect(m.preview.value).toBe('rendering');
    await until(() => !(m.preview.value !== 'settled'));
    await plugin.settle();
    expect(runs).toHaveLength(1);
    expect(m.preview.value).toBe('settled');
    expect(m.previewImage.value).toBeDefined();
    stop();
    sub.unsubscribe();
    m.dispose();
  });

  it('a failing quiet preview is logged (the runner’s entry), never posted on the status line', async () => {
    const due: (() => void)[] = [];
    const bridge = statusBridge(plugin, {
      timers: { setTimeout: (f: () => void) => due.push(f), clearTimeout: () => {} },
    });
    plugin.models.log.flush();
    const before = plugin.models.log.entries.value.length;
    // JPEG has no encoder in Node: the run fails
    const r = await plugin.commands.run(
      'export.image',
      { size: { width: 64, height: 48 }, format: 'jpeg' },
      { origin: 'person', quiet: true },
    );
    expect(r.ok).toBe(false);
    for (const f of due.splice(0)) f();
    plugin.models.log.flush();
    const added = plugin.models.log.entries.value.slice(before);
    expect(added.map((e) => [e.kind, e.code])).toEqual([['error', 'struct.export.format-unsupported']]);
    expect(bridge.status.current.value).toBeUndefined();
    expect(bridge.status.tasks.value).toEqual([]);
    bridge.dispose();
  });
});

describe('the image’s block is live', () => {
  it('asked again when a view attaches: “No view is attached” goes without an edit', async () => {
    const q = await defaultPlugin();
    try {
      await load1cbs(q);
      const m = new ExportImageModel(q, ports);
      expect(await m.check()).toBe('No view is attached');
      expect(m.reason.value).toBe('No view is attached');
      await q.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
      await until(() => !(m.reason.value !== undefined));
      expect(m.reason.value).toBeUndefined();
      m.dispose();
    } finally {
      await q.dispose();
    }
  });
});

describe('Copy (Safari’s clipboard; EC-192 without one)', () => {
  const isPng = (b: Uint8Array) => [...b.subarray(1, 4)].join() === [0x50, 0x4e, 0x47].join();

  it('the clipboard’s item is made at once, its PNG a promise (Safari takes a write only in the gesture)', async () => {
    const given: Promise<Blob>[] = [];
    const m = new ExportImageModel(plugin, {
      save: () => {},
      copyImage: (png) => {
        given.push(png);
        return png.then(() => {});
      },
    });
    const done = m.copy();
    // before anything was awaited: the port has its promise
    expect(given).toHaveLength(1);
    expect(given[0]).toBeInstanceOf(Promise);
    expect(await done).toBe('Copied the image');
    const blob = await given[0];
    expect(blob.type).toBe('image/png');
    expect(isPng(new Uint8Array(await blob.arrayBuffer()))).toBe(true);
    expect(m.copyFallback.value).toBeUndefined();
    m.dispose();
  });

  it('no clipboard for images, or the write refused: the PNG shown to copy by hand (v5’s), Done dismisses it', async () => {
    const none = new ExportImageModel(plugin, { save: () => {} });
    expect(await none.copy()).toBe('No clipboard for images here: copy the image shown, or Download');
    expect(isPng(none.copyFallback.value!)).toBe(true);
    none.copyFallback.set(undefined);
    const refused = new ExportImageModel(plugin, {
      save: () => {},
      copyImage: () => Promise.reject(new DOMException('Document is not focused', 'NotAllowedError')),
    });
    expect(await refused.copy()).toMatch(/^No clipboard for images here/);
    expect(isPng(refused.copyFallback.value!)).toBe(true);
    none.dispose();
    refused.dispose();
  });
});

describe('the overlays: in the preview as in the download; the Legend drawn in (viewer › Export, Outputs)', () => {
  it('Axes toggled: the preview is rendered with the axes (one render a toggle, the live canvas untouched)', async () => {
    const m = new ExportImageModel(plugin, ports, { debounceMs: 5 });
    const axes = () => (fake.props.at(-1) as { cameraHelper?: { axes?: { name: string } } })?.cameraHelper?.axes?.name;
    m.form.set('axes', true);
    await m.renderPreview();
    expect(axes()).toBe('on');
    m.form.set('axes', false);
    await m.renderPreview();
    expect(axes()).toBe('off');
  });

  it('Legend: the legends of the themes in use drawn over the picture’s top-right corner, its swatches their colors', async () => {
    const legends = plugin.models.lookMenu!.legends.value;
    expect(legends.length).toBeGreaterThan(0);
    const size = { width: 320, height: 200 };
    const run = async (legend: boolean) => {
      const r = await plugin.commands.run(
        'export.image',
        { size, format: 'rgba', ...(legend ? { overlays: { legend: true } } : {}) },
        { origin: 'person', quiet: true },
      );
      expect(r.ok, r.message).toBe(true);
      return r.value as Uint8Array;
    };
    const plain = await run(false);
    const drawn = await run(true);
    expect(drawn).not.toEqual(plain);
    // the first entry's swatch: its color, in the top-right panel
    const color = legends[0].legend.items[0].color;
    const rgb = [(color >> 16) & 255, (color >> 8) & 255, color & 255];
    let found = false;
    for (let y = 0; y < size.height / 2 && !found; y++)
      for (let x = size.width / 2; x < size.width && !found; x++) {
        const o = (y * size.width + x) * 4;
        if (drawn[o] === rgb[0] && drawn[o + 1] === rgb[1] && drawn[o + 2] === rgb[2]) found = true;
      }
    expect(found).toBe(true);
    // the bottom-left of the picture as it was
    const o = ((size.height - 2) * size.width + 2) * 4;
    expect([...drawn.subarray(o, o + 4)]).toEqual([...plain.subarray(o, o + 4)]);
  });

  it('Legend in a video: every frame the frame renderer gives has it', async () => {
    const plain = await plugin.models.export.frames({ size: { width: 160, height: 100 }, format: 'rgba' });
    const legend = await plugin.models.export.frames({
      size: { width: 160, height: 100 },
      format: 'rgba',
      overlays: { legend: true },
    });
    const a = await plain.frame();
    for (let i = 0; i < 2; i++) expect(await legend.frame()).not.toEqual(a);
  });
});
