/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { inflate } from '@molstar/core/util/zip/zip';
import type { SceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { engineLook } from '../../canvas/look.js';
import type { ExportPlan } from '../index.js';
import { encodePng } from '../png.js';
import { contentBox, cropRegion, drawnRegion, turnBox, withMargin } from '../render.js';
import type { ImageRequest } from '../plan.js';
import { fakeImagePass, pixelAt, withImagePass } from './fake-pass.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  p.plugin.detachCanvas();
  await p.run('canvas.set', { look: engineLook() });
});

/** A dry run with no view: the export model's path (`export.image`'s `when` blocks it headless), as a run's outcome. */
const resolved = (m: SceneTestPlugin, args: object) => {
  const r = m.models.export.resolve(args as ImageRequest);
  return 'refused' in r
    ? { ok: false as const, code: 'invalid', detail: { code: r.code, data: r.data } }
    : { ok: true as const, value: r };
};
const dry = async (args: object) => resolved(p, args);

describe('the export model: resolving a request (a dry run)', () => {
  it("resolves the canvas design's print size without rendering: 180 × 120 mm at 600 DPI", async () => {
    const r = await dry({ size: { width: 180, height: 120, unit: 'mm', dpi: 600 } });
    // the peak: the frame (48,217,680), the PNG's filtered rows (48,220,515) and the deflate's buffer (53,042,616)
    expect(r).toMatchObject({ ok: true, value: { width: 4252, height: 2835, tiles: 1, off: [], bytes: 149_480_811 } });
  });

  it('sizes by name; the viewport headless is `config.camera.headlessSize`; inches at the default DPI', async () => {
    expect((await dry({ size: '8k' })).ok && (await dry({ size: '8k' }))).toMatchObject({
      value: { width: 7680, height: 4320 },
    });
    expect(await dry({ size: 'viewport' })).toMatchObject({ value: { width: 1024, height: 768 } });
    expect(await dry({ size: { width: 2, height: 1, unit: 'in' } })).toMatchObject({
      value: { width: 600, height: 300 },
    });
  });

  it('past `config.export.image.maxPixels` is refused with the bound and, for a print size, the largest DPI (EC-361)', async () => {
    const r = await dry({ size: { width: 1000, height: 1000, unit: 'mm', dpi: 600 } });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
    expect(!r.ok && r.detail).toMatchObject({
      code: 'struct.export.too-large',
      data: { maxPixels: 16384 * 16384, maxDpi: 416 },
    });
    expect(await dry({ size: { width: 16385, height: 16384 } })).toMatchObject({
      ok: false,
      detail: { code: 'struct.export.too-large' },
    });
  });

  it('a format whose files cannot hold the image is refused before it renders; a PNG, or a crop that fits, is not', async () => {
    const size = { width: 20000, height: 400 };
    const r = await dry({ size, format: 'webp' });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
    expect(!r.ok && r.detail).toMatchObject({
      code: 'struct.export.too-large',
      data: { maxSide: 16383, width: 20000 },
    });
    expect(await dry({ size, format: 'png' })).toMatchObject({ ok: true });
    expect(await dry({ size, format: 'jpeg' })).toMatchObject({ ok: true });
    expect(await dry({ size: { width: 40000, height: 400 }, format: 'jpeg' })).toMatchObject({
      detail: { data: { maxSide: 32767 } },
    });
    const crop = { x: 0.5, y: 0, width: 0.5, height: 1 };
    expect(await dry({ size, format: 'webp', crop })).toMatchObject({ ok: true });
    expect(await dry({ size, format: 'webp', crop: { ...crop, expand: 7000 } })).toMatchObject({
      detail: { data: { width: 17000 } },
    });
  });

  it('a size under `config.export.crop.minPx`, an unknown preset, a crop outside the frame: invalid', async () => {
    expect(await dry({ size: { width: 16, height: 300 } })).toMatchObject({
      detail: { code: 'struct.export.bad-size' },
    });
    expect(await dry({ size: '16k' })).toMatchObject({ detail: { code: 'struct.export.bad-size' } });
    const crop = { x: 0.9, y: 0, width: 0.5, height: 0.5 };
    expect(await dry({ size: 'hd', crop })).toMatchObject({ detail: { code: 'struct.export.bad-crop' } });
    expect(await dry({ size: 'hd', crop: { x: 0, y: 0, width: 0.01, height: 0.5 } })).toMatchObject({
      detail: { code: 'struct.export.bad-crop' },
    });
  });

  it('the export model resolves each edit; a settled preview goes stale', () => {
    const m = p.models.export;
    m.setPreview('settled');
    m.edit({ size: 'full-hd' });
    expect(m.plan.value).toMatchObject({ width: 1920, height: 1080, tiles: 1 });
    expect(m.preview.value).toBe('stale');
    m.edit({ size: { width: 100_000, height: 100_000 } });
    expect(m.plan.value).toMatchObject({ code: 'struct.export.too-large' });
  });
});

describe('tiles: past the render target, known before any render', () => {
  let t: SceneTestPlugin;
  beforeAll(async () => {
    t = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 4096 } } } });
  });
  afterAll(() => t.dispose());

  it('8,192² on targets capped at 4,096 is a grid of 9; bloom tiles by its reach, illumination by the context', async () => {
    // the engine's occlusion (on by default) reaches past a 4,096 tile's overlap at this zoom: off here, see below
    await t.run('canvas.set', { look: { occlusion: { on: false } } });
    const r = resolved(t, { size: { width: 8192, height: 8192 }, format: 'rgba' });
    // the frame and one tile's read-back
    expect(r).toMatchObject({ ok: true, value: { tiles: 9, off: [], bytes: (8192 * 8192 + 4096 * 4096) * 4 } });
    // bloom's chain at 8,192 px reaches 960 px (7 levels): within what a tile overlaps, more tiles
    await t.run('canvas.set', { look: { bloom: { on: true, params: { mode: 'luminosity' } } } });
    const bloom = resolved(t, { size: { width: 8192, height: 8192 } });
    expect(bloom).toMatchObject({ ok: true, value: { tiles: 16, off: [] } });
    await t.run('canvas.set', { look: { bloom: { on: false }, illumination: { on: true } } });
    // its paths past the tile read the frame's context, which keeps its tracing input: more memory
    const lit = resolved(t, { size: { width: 8192, height: 8192 } });
    expect(lit).toMatchObject({ ok: true, value: { tiles: 9, off: [] } });
    expect(lit.ok && (lit.value as ExportPlan).bytes).toBeGreaterThan((8192 * 8192 + 4096 * 4096) * 4);
    await t.run('canvas.set', { look: { illumination: { on: false } } });
  });

  it('with `config.export.image.guardBand: auto` the frame renders past its edges: a frame fitting a target tiles once its band does not', async () => {
    const q = await sceneTestPlugin({
      config: { export: { tile: { maxTargetPx: 4096 }, image: { guardBand: 'auto' } } },
    });
    try {
      await q.run('canvas.set', { look: { occlusion: { on: false }, outline: { on: true } } });
      // the frame and its band read back beside the frame
      const fits = resolved(q, { size: { width: 2048, height: 2048 }, format: 'rgba' });
      expect(fits).toMatchObject({ ok: true, value: { tiles: 1 } });
      expect((fits.ok && (fits.value as ExportPlan).bytes)!).toBeGreaterThan(2048 * 2048 * 4 * 2);
      const edge = resolved(q, { size: { width: 4096, height: 4096 }, format: 'rgba' });
      expect(edge).toMatchObject({ ok: true, value: { tiles: 4 } });
      // the request's over the config's
      const off = resolved(q, { size: { width: 4096, height: 4096 }, format: 'rgba', guardBand: 'off' });
      expect(off).toMatchObject({ ok: true, value: { tiles: 1 } });
    } finally {
      await q.dispose();
    }
  });

  it('counts the reach by the view as laid out, whatever scale it is shown at', async () => {
    const q = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 256 } } } });
    try {
      const heights = new Set<number | undefined>();
      const occlusion = {
        ...DefaultCanvasEffects.find((e) => e.id === 'occlusion')!,
        reach: (_: unknown, view: { canvasHeight?: number }) => (heights.add(view.canvasHeight), 0),
      };
      const standIn = withImagePass(standInCanvasHost([640, 480]), fakeImagePass());
      Object.assign(standIn.canvas3d, { effects: new EffectList([occlusion]), shownScale: 0.5 });
      await q.plugin.attachCanvas(standIn.host);
      await q.run('canvas.set', { look: { occlusion: { on: true } } });
      heights.clear();
      expect(resolved(q, { size: { width: 1024, height: 1024 } })).toMatchObject({ ok: true });
      expect([...heights]).toEqual([960]);
    } finally {
      await q.dispose();
    }
  });

  it('an effect reaching past what a tile can overlap and reading no context is turned off for the render', async () => {
    const q = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 256 } } } });
    try {
      // depth of field at its widest (0.15 heights: 154 px of 1024) past what a tile of 256 can overlap (96), reading no
      // context
      await q.run('canvas.set', {
        look: { occlusion: { on: false }, depthOfField: { on: true, params: { blurReach: 0.15 } } },
      });
      const r = resolved(q, { size: { width: 1024, height: 1024 } });
      expect(r).toMatchObject({ ok: true, value: { off: ['dof'] } });
    } finally {
      await q.dispose();
    }
  });
});

describe('one image path: export.image and StructView.image', () => {
  it('with no view a run is blocked, and so the dry run through the command; the export model resolves it', async () => {
    await expect(p.run('export.image', { size: 'hd' })).rejects.toMatchObject({
      code: 'struct.view.none',
      run: 'blocked',
    });
    const d = await p.plugin.commands.run('export.image', { size: 'hd' }, { dryRun: true });
    expect(d).toMatchObject({ ok: false, code: 'blocked', detail: { code: 'struct.view.none' } });
    expect(p.models.export.resolve({ size: 'hd' })).toMatchObject({ width: 1280, height: 720 });
    // with a view, the command's dry run answers; while its canvas is made both wait for it, the plan read then
    const attached = p.plugin.attachCanvas(withImagePass(standInCanvasHost([320, 200]), fakeImagePass()).host);
    expect(p.plugin.canvas.value.status).toBe('making');
    const planned = p.plugin.commands.run('export.image', { size: 'hd' }, { dryRun: true });
    const image = p.plugin.commands.run('export.image', { size: 'viewport' });
    await attached;
    expect(await planned).toMatchObject({ ok: true, value: { width: 1280, height: 720 } });
    expect(await image).toMatchObject({ ok: true, message: '320 × 200' });
  });

  it('a crop box is clamped to the frame: 1001 px wide, from the middle, half of it', async () => {
    expect(cropRegion({ x: 0.5, y: 0, width: 0.5, height: 1 }, 1001, 40)).toEqual({
      x: 501,
      y: 0,
      width: 500,
      height: 40,
    });
    const fake = fakeImagePass();
    const view = await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const px = (await view.image({
      size: { width: 1001, height: 40 },
      crop: { x: 0.5, y: 0, width: 0.5, height: 1 },
      format: 'rgba',
    })) as Uint8Array;
    expect(px.length).toBe(500 * 40 * 4);
    expect(fake.calls.at(-1)?.options?.region).toEqual({ x: 501, y: 0, width: 500, height: 40 });
  });

  it('a PNG of the frame, the same bytes through the view; the canvas untouched; no undo step', async () => {
    const fake = fakeImagePass();
    const standIn = withImagePass(standInCanvasHost([320, 200]), fake);
    const view = await p.plugin.attachCanvas(standIn.host);
    const before = JSON.stringify(standIn.props);
    const steps = p.models.history.steps.value.length;
    const png = (await p.run<Uint8Array>('export.image', { size: { width: 64, height: 48 } })).data!;
    expect([...png.subarray(1, 4)]).toEqual([0x50, 0x4e, 0x47]);
    const again = (await view.image({ size: { width: 64, height: 48 } })) as Uint8Array;
    expect(again).toEqual(png);
    expect(JSON.stringify(standIn.props)).toBe(before);
    expect(p.models.history.steps.value.length).toBe(steps);
    // the viewport is the view's size
    const rgba = (await view.image({ size: 'viewport', format: 'rgba' })) as Uint8Array;
    expect(rgba.length).toBe(320 * 200 * 4);
  });

  it('cancelled while it draws, an image of one tile is none', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost([320, 200]), fake).host);
    const stop = new AbortController();
    const pixels = fake.pass.getPixels.bind(fake.pass);
    fake.pass.getPixels = (async (...args: Parameters<typeof pixels>) => {
      const r = await pixels(...args);
      stop.abort();
      return r;
    }) as typeof pixels;
    const r = await p.plugin.commands.run('export.image', { size: 'viewport' }, { signal: stop.signal });
    expect(r).toMatchObject({ ok: false, code: 'aborted' });
  });

  it("the Export view's run: a print size (20 × 10 mm at 254 DPI) cropped to its right half, a PNG of 100 × 100", async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const png = (
      await p.run<Uint8Array>('export.image', {
        size: { width: 20, height: 10, unit: 'mm', dpi: 254 },
        crop: { x: 0.5, y: 0, width: 0.5, height: 1 },
        format: 'png',
      })
    ).data!;
    const ihdr = new DataView(png.buffer, png.byteOffset + 16, 8);
    expect([ihdr.getUint32(0), ihdr.getUint32(4)]).toEqual([100, 100]);
    expect(fake.calls.at(-1)?.options?.region).toEqual({ x: 100, y: 0, width: 100, height: 100 });
  });

  it("the path tracer's option (v5's): extra iterations over the canvas's; else the config's", async () => {
    const fake = fakeImagePass();
    const standIn = withImagePass(standInCanvasHost(), fake);
    await p.plugin.attachCanvas(standIn.host);
    const ill = () => fake.props.at(-1)!.illumination as Pick<typeof own, 'maxIterations' | 'rendersPerFrame'>;
    const own = standIn.props.illumination;
    await p.run('export.image', { size: { width: 64, height: 48 }, format: 'rgba' });
    // `config.illumination.exportIterations`: 128 of the canvas's iterations, the pass's log2
    expect(ill().maxIterations).toBe(7);
    expect(ill().rendersPerFrame).toEqual(own.rendersPerFrame);
    await p.run('export.image', {
      size: { width: 64, height: 48 },
      format: 'rgba',
      illumination: { extraIterations: 2 },
    });
    // the canvas's rays doubled twice, each an iteration of its own
    expect(2 ** ill().maxIterations).toBe(2 ** (own.maxIterations + 2) * own.rendersPerFrame[1]);
    expect(ill().rendersPerFrame).toEqual([1, 1]);
  });

  it('a crop box reads only its part of the frame; auto crops to the content box', async () => {
    const fake = fakeImagePass();
    const view = await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const box = (await view.image({
      size: { width: 200, height: 100 },
      crop: { x: 0.25, y: 0.5, width: 0.5, height: 0.5 },
      format: 'rgba',
    })) as Uint8Array;
    expect(fake.calls.at(-1)?.options?.region).toEqual({ x: 50, y: 50, width: 100, height: 50 });
    expect(box.length).toBe(100 * 50 * 4);
    const auto = (await view.image({ size: { width: 200, height: 100 }, crop: 'auto', format: 'rgba' })) as Uint8Array;
    // the disc of radius 25 about (100, 50), 49 px across, and Auto-crop's margin (`config.export.crop.autoMargin`, 5%
    // of the box a side): 55 px, the disc's middle at (27, 27)
    expect(p.plugin.config.export.crop.autoMargin).toBe(0.05);
    expect(auto.length).toBe(55 * 55 * 4);
    expect([...auto.subarray(27 * 55 * 4 + 27 * 4, 27 * 55 * 4 + 27 * 4 + 4)]).toEqual([...pixelAt(100, 50)]);
  });

  it("a crop's Expand: frame pixels on each side of a drawn box or Auto-crop's, clamped at the frame's edge", async () => {
    const fake = fakeImagePass();
    const view = await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const size = { width: 200, height: 100 };
    // a drawn box 100 × 50 at (50, 50), 10 px a side: up to the frame's bottom edge (60 px high, not 70)
    await view.image({ size, crop: { x: 0.25, y: 0.5, width: 0.5, height: 0.5, expand: 10 }, format: 'rgba' });
    expect(fake.calls.at(-1)?.options?.region).toEqual({ x: 40, y: 40, width: 120, height: 60 });
    expect(drawnRegion({ x: 0.25, y: 0.5, width: 0.5, height: 0.5, expand: 10 }, 200, 100)).toEqual({
      x: 40,
      y: 40,
      width: 120,
      height: 60,
    });
    // Auto-crop's 55 px box (the disc and its margin) and 10 px a side: 75; 30 px a side reaches the top and bottom
    const auto = (expand: number) => view.image({ size, crop: { auto: true, expand }, format: 'rgba' });
    expect(((await auto(10)) as Uint8Array).length).toBe(75 * 75 * 4);
    expect(((await auto(30)) as Uint8Array).length).toBe(115 * 100 * 4);
    // the plan's peak counts Auto-crop's copy with its Expand as without
    expect(await dry({ size, crop: { auto: true, expand: 5 } })).toEqual(await dry({ size, crop: 'auto' }));
    // an Expand under 0 or not a number: invalid before any render, said as such (`struct.export.bad-crop`)
    for (const expand of [-1, Number.NaN]) {
      const r = p.models.export.resolve({ size, crop: { auto: true, expand } });
      expect(r).toMatchObject({ code: 'struct.export.bad-crop', data: { expand } });
      expect((r as { refused: string }).refused).toMatch(/^Expand is a number of pixels, 0 or more/);
    }
  });

  it('auto compares against the background drawn, the canvas’s (a shown white over the look’s black), as v5', async () => {
    const fake = fakeImagePass();
    const view = await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    await p.plugin.commands.run('canvas.set-shown-background', { color: 0xffffff });
    try {
      await p.plugin.settle();
      const auto = (await view.image({
        size: { width: 200, height: 100 },
        crop: 'auto',
        format: 'rgba',
      })) as Uint8Array;
      // the disc and its margin (55 px a side), never the whole frame read as content against the look's black
      expect(auto.length).toBe(55 * 55 * 4);
    } finally {
      await p.plugin.commands.run('canvas.set-shown-background', { color: null });
    }
  });

  it("Auto-crop's margin is kept inside the frame: a box at the edge grows inward only", () => {
    expect(withMargin({ x: 10, y: 10, width: 100, height: 50 }, 200, 100, 0.05)).toEqual({
      x: 5,
      y: 7,
      width: 110,
      height: 56,
    });
    expect(withMargin({ x: 0, y: 0, width: 200, height: 100 }, 200, 100, 0.05)).toEqual({
      x: 0,
      y: 0,
      width: 200,
      height: 100,
    });
    expect(withMargin({ x: 190, y: 0, width: 10, height: 10 }, 200, 100, 0)).toEqual({
      x: 190,
      y: 0,
      width: 10,
      height: 10,
    });
  });

  it("a turn's box: the sphere grown to the camera's target, projected; the whole frame with the camera inside", () => {
    const camera = { position: [0, 0, 100], target: [0, 0, 0], fov: Math.PI / 2, mode: 'orthographic' as const };
    // 10 + 0 at 100 with tan(fov / 2) = 1: a tenth of the half-height, 5 px of a 100 px high frame
    expect(turnBox({ sphere: { center: [0, 0, 0], radius: 10 }, camera }, 200, 100)).toEqual({
      x: 95,
      y: 45,
      width: 10,
      height: 10,
    });
    // off the target by 10: as a sphere of 20 about it
    expect(turnBox({ sphere: { center: [10, 0, 0], radius: 10 }, camera }, 200, 100)).toEqual({
      x: 90,
      y: 40,
      width: 20,
      height: 20,
    });
    // perspective: the tangent cone (20 at 100: 20 / √9600 of the half-height)
    const persp = { ...camera, mode: 'perspective' as const };
    const k = (20 / Math.sqrt(9600)) * 50;
    expect(turnBox({ sphere: { center: [0, 0, 0], radius: 20 }, camera: persp }, 200, 100)).toEqual({
      x: Math.floor(100 - k),
      y: Math.floor(50 - k),
      width: Math.ceil(100 + k) - Math.floor(100 - k),
      height: Math.ceil(50 + k) - Math.floor(50 - k),
    });
    const whole = { x: 0, y: 0, width: 200, height: 100 };
    expect(turnBox({ sphere: { center: [0, 0, 0], radius: 150 }, camera: persp }, 200, 100)).toEqual(whole);
    expect(turnBox({ sphere: { center: [0, 0, 0], radius: 0 }, camera: persp }, 200, 100)).toEqual(whole);
  });

  it('a tiled render reports each tile ("Rendering 4 of 49 tiles") and warns once of what it turned off', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake, 256).host);
    // depth of field at its widest (0.15 heights: 105 px of 700) past what a tile of 256 can overlap (96), reading no
    // context
    await p.run('canvas.set', { look: { depthOfField: { on: true, params: { blurReach: 0.15 } } } });
    const progress: string[] = [];
    const r = await p.plugin.commands.run(
      'export.image',
      { size: { width: 700, height: 700 }, format: 'rgba' },
      {
        onProgress: (e) => progress.push(e.label ?? ''),
      },
    );
    expect(r.ok).toBe(true);
    expect(fake.calls.at(-1)?.tiles).toBeGreaterThan(1);
    expect(progress).toContain('Rendering 4 of 49 tiles');
    expect(p.plugin.issues.value.filter((i) => i.code === 'struct.export.effects-off')).toHaveLength(1);
    expect(fake.props.at(-1)).toMatchObject({ postprocessing: { dof: { name: 'off' } } });
    await p.run('canvas.set', { look: { depthOfField: { on: false } } });
  });

  it("JPEG and WebP encode at v5's quality, 0.9, unless the request gives one", async () => {
    const asked: { type?: string; quality?: number }[] = [];
    class Offscreen {
      getContext() {
        return { putImageData() {} };
      }
      async convertToBlob(o: { type?: string; quality?: number }) {
        asked.push(o);
        return new Blob([new Uint8Array(4)], { type: o.type });
      }
    }
    class Data {}
    vi.stubGlobal('OffscreenCanvas', Offscreen);
    vi.stubGlobal('ImageData', Data);
    try {
      await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
      await p.run('export.image', { size: { width: 64, height: 64 }, format: 'jpeg' });
      await p.run('export.image', { size: { width: 64, height: 64 }, format: 'webp', quality: 0.5 });
      expect(asked).toEqual([
        { type: 'image/jpeg', quality: 0.9 },
        { type: 'image/webp', quality: 0.5 },
      ]);
      const params = p.command('export.image')!.params!() as { quality: { defaultValue: number } };
      expect(params.quality.defaultValue).toBe(0.9);
    } finally {
      vi.unstubAllGlobals();
    }
  });

  describe('JPEG HDR (a JPEG with its gain map)', () => {
    /** The browser's encoder stubbed: a JPEG of a few bytes per call, its type and quality kept. */
    function stubEncoder() {
      const asked: { type?: string; quality?: number }[] = [];
      class Offscreen {
        getContext() {
          return { putImageData() {} };
        }
        async convertToBlob(o: { type?: string; quality?: number }) {
          asked.push(o);
          const jfif = [0xff, 0xe0, 0x00, 0x10, 0x4a, 0x46, 0x49, 0x46, 0x00, 1, 1, 0, 0, 1, 0, 1, 0, 0];
          return new Blob([Uint8Array.from([0xff, 0xd8, ...jfif, 0xff, 0xd9])], { type: o.type });
        }
      }
      vi.stubGlobal('OffscreenCanvas', Offscreen);
      vi.stubGlobal('ImageData', class {});
      return asked;
    }
    const text = async (b: unknown) =>
      new TextDecoder('latin1').decode(new Uint8Array(await (b as Blob).arrayBuffer()));

    it('the standard JPEG with its gain map: the HDR image read at the same frame, at the quality asked', async () => {
      const asked = stubEncoder();
      try {
        const fake = fakeImagePass({ hdr: 3 });
        await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
        const image = (
          await p.run<Blob>('export.image', {
            size: { width: 64, height: 64 },
            format: 'jpeg-hdr',
            quality: 0.8,
            headroom: 8,
          })
        ).data!;
        expect(fake.hdrCalls).toEqual([{ width: 64, height: 64 }]);
        // the standard image and the gain map, both JPEGs at the quality asked
        expect(asked).toEqual([
          { type: 'image/jpeg', quality: 0.8 },
          { type: 'image/jpeg', quality: 0.8 },
        ]);
        expect(image.type).toBe('image/jpeg');
        expect(await text(image)).toContain('hdrgm:Version');
        const params = p.command('export.image')!.params!() as { headroom: { defaultValue: number } };
        expect(params.headroom.defaultValue).toBe(4);
      } finally {
        vi.unstubAllGlobals();
      }
    });

    it('a plain JPEG, said once, where nothing is brighter than white or the device has no half-float images', async () => {
      stubEncoder();
      try {
        for (const hdr of [1, undefined]) {
          const before = p.plugin.issues.value.filter((i) => i.code === 'struct.export.no-hdr').length;
          p.plugin.detachCanvas();
          await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass({ hdr })).host);
          const image = (await p.run<Blob>('export.image', { size: { width: 64, height: 64 }, format: 'jpeg-hdr' }))
            .data!;
          expect(await text(image)).not.toContain('hdrgm');
          const said = p.plugin.issues.value.filter((i) => i.code === 'struct.export.no-hdr');
          expect(said.length).toBe(before + 1);
          expect(said.at(-1)!.message).toContain(hdr === 1 ? 'brighter than white' : 'half-float');
        }
      } finally {
        vi.unstubAllGlobals();
      }
    });
  });

  it('JPEG with no encoder on the platform (Node) fails with its code', async () => {
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
    await expect(p.run('export.image', { size: 'hd', format: 'jpeg' })).rejects.toMatchObject({
      code: 'struct.export.format-unsupported',
    });
  });
});

describe("a quiet run (a view's preview: plugin › Reporting › Tasks)", () => {
  it('lists no task, holds no queue, and its `command` occurrence says `quiet`; a run without it does all three', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost([320, 200]), fake).host);
    const tasks = new Set<string>();
    const running = new Set<string>();
    const heard: { id: string; quiet?: true }[] = [];
    const subs = [
      p.models.tasks.list.subscribe((l) => {
        for (const t of l) tasks.add(t.label);
      }),
      p.models.export.queue.subscribe((q) => q.running && running.add(q.running.label)),
      p.plugin.events.command.subscribe((e) => heard.push({ id: e.id, ...(e.quiet ? { quiet: e.quiet } : {}) })),
    ];
    const args = { size: { width: 64, height: 48 }, format: 'rgba' } as const;
    expect((await p.plugin.commands.run('export.image', args, { quiet: true })).ok).toBe(true);
    expect([[...tasks], [...running], heard]).toEqual([[], [], [{ id: 'export.image', quiet: true }]]);
    const held = new Set<boolean>();
    const sub = p.models.tasks.list.subscribe((l) => {
      for (const t of l) held.add(!!t.holds);
    });
    expect((await p.plugin.commands.run('export.image', args)).ok).toBe(true);
    sub.unsubscribe();
    // a person waits on it: its task holds the app (the viewer's overlay; plugin › Reporting › Tasks)
    expect([...held]).toEqual([true]);
    expect([...tasks]).toEqual(['Export image']);
    expect([...running]).toEqual(['Image 64 × 48']);
    expect(heard.at(-1)).toEqual({ id: 'export.image' });
    for (const s of subs) s.unsubscribe();
  });
});

describe('one export at a time', () => {
  it('`queue: wait` runs a second after the first; `refuse` blocks it while one runs', async () => {
    const q = await sceneTestPlugin({ config: { export: { queue: 'refuse' } } });
    try {
      let release!: () => void;
      const hold = new Promise<void>((r) => (release = r));
      await q.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass({ hold })).host);
      const first = q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' });
      await Promise.resolve();
      const second = await q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' });
      expect(second).toMatchObject({ ok: false, code: 'blocked', detail: { code: 'struct.export.busy' } });
      release();
      expect((await first).ok).toBe(true);
    } finally {
      await q.dispose();
    }
  });
});

describe('the encoder and the content box', () => {
  it('PNG: the signature, the header, the rows back by inflating', async () => {
    const px = new Uint8Array(3 * 2 * 4).map((_, i) => (i * 37) & 255);
    const png = await encodePng(px, 3, 2);
    const view = new DataView(png.buffer, png.byteOffset);
    expect([view.getUint32(16), view.getUint32(20)]).toEqual([3, 2]);
    const idatLength = view.getUint32(33);
    const idat = png.slice(41, 41 + idatLength);
    const raw = await inflate(SyncRuntimeContext, idat);
    expect([...raw.subarray(1, 13)]).toEqual([...px.subarray(0, 12)]);
    expect([...raw.subarray(14, 26)]).toEqual([...px.subarray(12, 24)]);
  });

  it('the content box is what differs from the background, or what is not transparent', () => {
    const px = new Uint8Array(4 * 4 * 4).fill(255);
    px.set([0, 0, 0, 255], (2 * 4 + 1) * 4);
    expect(contentBox(px, 4, 4, 0xffffff, false)).toEqual({ x: 1, y: 2, width: 1, height: 1 });
    expect(contentBox(new Uint8Array(16 * 4), 4, 4, 0xffffff, true)).toEqual({ x: 0, y: 0, width: 4, height: 4 });
  });
});

describe("the overlap follows the effects' reach at the camera", () => {
  let t: SceneTestPlugin;
  beforeAll(async () => {
    t = await sceneTestPlugin({ config: { export: { tile: { maxTargetPx: 4096 } } } });
  });
  afterAll(() => t.dispose());

  it("occlusion's sample radius and shadow's march count; past what a tile can overlap occlusion reads the frame's context", async () => {
    const frame = { size: { width: 8192, height: 8192 } };
    await t.run('canvas.set', { look: { occlusion: { on: true }, shadow: { on: true } } });
    // far away: occlusion's 2^5 world units are a few pixels, the floor's overlap is enough
    await t.run('camera.set', { camera: { position: [0, 0, 5000], target: [0, 0, 0], radius: 20 } });
    expect(resolved(t, frame)).toMatchObject({ ok: true, value: { tiles: 9, off: [] } });
    // close in: 2^5 world units span more than a tile can overlap: occlusion's samples past it read the context
    await t.run('camera.set', { camera: { position: [0, 0, 60], target: [0, 0, 0], radius: 20 } });
    const near = resolved(t, frame);
    expect(near.ok && (near.value as ExportPlan).off).toEqual([]);
    await t.run('canvas.set', { look: { occlusion: { on: false }, shadow: { on: false } } });
  });

  it("the model's plan follows the look: re-resolved when it changes", async () => {
    // no effect reaching past a tile's overlap (the engine's occlusion is on by default)
    await t.run('canvas.set', { look: { occlusion: { on: false }, shadow: { on: false } } });
    t.models.export.edit({ size: { width: 8192, height: 8192 } });
    expect(t.models.export.plan.value).toMatchObject({ off: [] });
    t.models.export.setPreview('settled');
    const before = t.models.export.plan.value;
    await t.run('canvas.set', { look: { illumination: { on: true } } });
    // its paths past a tile read the frame's context (its tracing input kept: more memory)
    expect(t.models.export.plan.value).toMatchObject({ off: [] });
    expect(t.models.export.plan.value).not.toEqual(before);
    // a settled preview of another plan is stale (EC-195)
    expect(t.models.export.preview.value).toBe('stale');
    await t.run('canvas.set', { look: { illumination: { on: false } } });
  });
});

describe('the queue', () => {
  it('a second export waits, listed in `waiting`; it starts when the first ends', async () => {
    const q = await sceneTestPlugin();
    try {
      let release!: () => void;
      const hold = new Promise<void>((r) => (release = r));
      await q.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass({ hold })).host);
      const first = q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' });
      const second = q.plugin.commands.run('export.image', { size: 'full-hd', format: 'rgba' });
      const waiting = () => q.models.export.queue.value.waiting;
      await until(() => !!waiting().length);
      const seen = [...waiting()];
      release();
      expect(seen).toHaveLength(1);
      expect(seen[0]).toMatch(/^Export image \d+$/);
      expect((await first).ok && (await second).ok).toBe(true);
      expect(q.models.export.queue.value.waiting).toEqual([]);
    } finally {
      await q.dispose();
    }
  });

  it('`refuse`: a quiet run in flight (a preview) never makes a person’s export busy: it waits its turn', async () => {
    const q = await sceneTestPlugin({ config: { export: { queue: 'refuse' } } });
    const gates: (() => void)[] = [];
    try {
      let release!: () => void;
      const hold = new Promise<void>((r) => (release = r));
      gates.push(release);
      await q.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass({ hold })).host);
      const args = { size: { width: 64, height: 48 }, format: 'rgba' } as const;
      const preview = q.plugin.commands.run('export.image', args, { quiet: true });
      await until(() => !!q.plugin.commands.runs.value.some((r) => r.status === 'running'));
      // the person's Download while the preview renders
      const person = q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' });
      release();
      expect((await preview).ok).toBe(true);
      expect(await person).toMatchObject({ ok: true });
      // a person's in flight still makes another person's busy
      const both = [
        q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' }),
        q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' }),
      ];
      expect((await Promise.all(both)).filter((o) => !o.ok)).toHaveLength(1);
    } finally {
      for (const g of gates) g();
      await q.dispose();
    }
  });

  it('a quiet run never ends the `running` export it did not start (the busy overlay stays)', async () => {
    const q = await sceneTestPlugin();
    try {
      await q.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
      // a person's export holding the app, as its tiles report
      const running = { label: 'Image 7680 × 4320', done: 3, of: 9, unit: 'tiles' } as const;
      q.models.export.setQueue({ running, waiting: [] });
      const r = await q.plugin.commands.run(
        'export.image',
        { size: { width: 64, height: 48 }, format: 'rgba' },
        { quiet: true },
      );
      expect(r.ok).toBe(true);
      expect(q.models.export.queue.value.running).toEqual(running);
      q.models.export.setQueue({ waiting: [] });
    } finally {
      await q.dispose();
    }
  });

  it('`refuse`: two dispatches at once never both run', async () => {
    const q = await sceneTestPlugin({ config: { export: { queue: 'refuse' } } });
    try {
      let release!: () => void;
      const hold = new Promise<void>((r) => (release = r));
      await q.plugin.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass({ hold })).host);
      const both = [
        q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' }),
        q.plugin.commands.run('export.image', { size: 'hd', format: 'rgba' }),
      ];
      release();
      const outcomes = await Promise.all(both);
      expect(outcomes.filter((o) => o.ok)).toHaveLength(1);
      expect(outcomes.find((o) => !o.ok)).toMatchObject({ detail: { code: 'struct.export.busy' } });
    } finally {
      await q.dispose();
    }
  });
});
