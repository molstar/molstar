/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { dragCrop } from '@molstar/ui/picture/crop-box';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import {
  cameraFacts,
  ExportFilesModel,
  ExportImageModel,
  outputsTitle,
  type ExportPorts,
  ImageParams,
} from '../views/export/export-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// v5's screenshot and state controls and the Export sections, each run where it is now (viewer › Export; the
// slice's v5 fidelity: a row is a run, not a line in a table). v5's params are read from its source, so a param v5
// gains is a row this file lacks.

let plugin: StructPlugin;
const saved: StructFile[] = [];
const ports: ExportPorts = { save: (f) => void saved.push(f), copyText: async () => {} };
// a view with no GPU: each row runs for real through the one image path
const fake = fakeImagePass();
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  await plugin.attachCanvas(withImagePass(standInCanvasHost([400, 300]), fake).host);
});
afterAll(() => plugin.dispose());

/** v5's `ViewportScreenshotHelper.createParams` keys, its resolution and format cases, from its source. */
function v5Screenshot() {
  const src = readFileSync(
    resolve(import.meta.dirname, '../../../../engine/core/src/util/viewport-screenshot.ts'),
    'utf8',
  );
  const body = src.slice(src.indexOf('private createParams()'), src.indexOf('private _params'));
  const keys = [...body.matchAll(/^ {6}(\w+): /gm)].map((m) => m[1]);
  const options = (name: string) => {
    const at = body.indexOf(`${name}: PD.MappedStatic(`);
    const from = body.indexOf('options: [', at);
    const opts = body.slice(from, body.indexOf('\n        },', from));
    return [...new Set([...opts.matchAll(/\['([\w-]+)'/g)].map((m) => m[1]))];
  };
  return { keys, resolutions: options('resolution'), formats: options('format') };
}

const image = () => new ExportImageModel(plugin, ports);
const plan = (m: ExportImageModel) => m.plan.value as { width: number; height: number };

/** v5's screenshot params → where now, each run. */
const V5Screenshot: Record<string, () => void | Promise<void>> = {
  resolution: () => {
    // v5's cases by its names; ours by the design's (Ultra HD is 4K, 8K Ultra HD is 8K), the same pixels
    const v5: Record<string, [string, number?, number?]> = {
      viewport: ['viewport'],
      hd: ['hd', 1280, 720],
      'full-hd': ['full-hd', 1920, 1080],
      'ultra-hd': ['uhd', 3840, 2160],
      '8k-ultra-hd': ['8k', 7680, 4320],
      custom: ['custom', 1920, 1080],
    };
    expect(Object.keys(v5).sort()).toEqual([...v5Screenshot().resolutions].sort());
    for (const [ours, w, h] of Object.values(v5)) {
      const m = image();
      m.form.set('resolution', ours as never);
      if (w) expect(plan(m)).toMatchObject({ width: w, height: h });
    }
  },
  format: () => {
    expect(v5Screenshot().formats.sort()).toEqual(['jpeg', 'jpeg-hdr', 'png', 'webp']);
    for (const f of ['png', 'jpeg', 'jpeg-hdr', 'webp'] as const) {
      const m = image();
      m.form.set('format', f);
      expect(m.request.value.format).toBe(f);
      // v5's quality, its default 0.9, for JPEG and WebP
      if (f !== 'png') expect(m.request.value.quality).toBe(0.9);
      // v5's JPEG HDR headroom, its default 4
      if (f === 'jpeg-hdr') expect(m.request.value.headroom).toBe(4);
    }
  },
  transparent: () => {
    const m = image();
    m.form.set('transparent', true);
    expect(m.request.value.transparent).toBe(true);
  },
  axes: () => {
    const m = image();
    m.form.set('axes', true);
    expect(m.request.value.overlays).toEqual({ axes: true });
    // the axes' own params (v5's CameraHelperParams.axes): the canvas settings' camera helper (viewer › Looks)
    expect(Object.keys((DeviceParams.cameraHelper as { params: object }).params)).toContain('axes');
  },
  scale: () => {
    const m = image();
    m.form.set('scale', true);
    expect(m.request.value.overlays).toEqual({ scale: true });
    expect(Object.keys((DeviceParams.cameraHelper as { params: object }).params)).toContain('scale');
  },
  illumination: async () => {
    // v5's extra iterations of the path tracer: the image's, sent with the look's illumination on (its iteration time
    // retired: an image traces at the quality its iteration sets)
    const m = image();
    m.form.set('extraIterations', 3);
    expect(m.request.value.illumination).toBeUndefined();
    await plugin.commands.run('canvas.set', { look: { illumination: { on: true } } } as never);
    try {
      expect(m.request.value.illumination).toEqual({ extraIterations: 3 });
      await m.render();
      const own = fake.props.at(-1)!.illumination as { maxIterations: number };
      expect(own.maxIterations).toBeGreaterThan(0);
    } finally {
      await plugin.commands.run('canvas.set', { look: { illumination: { on: false } } } as never);
    }
  },
};

describe("v5's screenshot (packages/engine/core/src/util/viewport-screenshot.ts) → the Export tab's Image", () => {
  it('every param of v5’s is a row here', () => {
    expect(v5Screenshot().keys.sort()).toEqual(Object.keys(V5Screenshot).sort());
  });
  for (const [k, run] of Object.entries(V5Screenshot)) it(`v5 ${k}`, run);

  it('v5 Auto-crop, Crop (once, then editable), Reset crop, Copy, Download: each run over the view', async () => {
    const m = image();
    // Auto-crop: its box only once the preview settled
    m.autoCrop.set(true);
    expect(m.request.value.crop).toBe('auto');
    await m.renderPreview();
    const auto = m.autoBox.value!;
    expect(auto.width).toBeLessThan(1);
    // Crop: the content box with v5's tenth around it, once; then a box like a drawn one
    expect(await m.cropToContent()).toBe(true);
    const box = m.crop.value!;
    expect(m.autoCrop.value).toBe(false);
    expect(box.width).toBeGreaterThan(auto.width);
    expect(box.x).toBeLessThan(auto.x);
    m.setCrop(dragCrop(box, 'move', 4 / 400, 0));
    expect(m.crop.value!.x).toBeCloseTo(box.x + 4 / 400, 10);
    expect(m.request.value.crop).toEqual(m.crop.value);
    // Reset crop: the whole frame (v5's), Auto-crop off
    m.resetCrop();
    expect(m.request.value.crop).toBeUndefined();
    expect(m.autoCrop.value).toBe(false);
    expect(m.crop.value).toBeUndefined();
    // Copy and Download: the image path's PNG, to the clipboard port and the save port
    const copied: Promise<Blob>[] = [];
    const c = new ExportImageModel(plugin, { ...ports, copyImage: (png) => (copied.push(png), png.then(() => {})) });
    expect(await c.copy()).toBe('Copied the image');
    expect((await copied[0]).type).toBe('image/png');
    expect(await m.download()).toBe('Saved molstar-image.png');
    expect(saved.at(-1)!.type).toBe('image/png');
    m.dispose();
    c.dispose();
  });

  it("v5's Custom minimum (128 px a side)", () => {
    expect([ImageParams.width.min, ImageParams.height.min]).toEqual([128, 128]);
  });

  it('Guard band (not v5’s): the config’s at first, sent where it differs, the image pass rendering past the edges', async () => {
    const m = image();
    expect(m.form.values.value.guardBand).toBe(false);
    expect(m.request.value.guardBand).toBeUndefined();
    m.form.set('guardBand', true);
    expect(m.request.value.guardBand).toBe('auto');
    await m.render();
    expect(fake.props.at(-1)!.guardBand).toEqual({ name: 'auto', params: {} });
    m.dispose();
  });

  it('v5 camera info (Position … Radius) and Copy MVS JSON', async () => {
    const r = await plugin.commands.run('camera.snapshot', {});
    const f = cameraFacts(r.value!);
    expect(f.rows.map(([k]) => k)).toEqual(
      expect.arrayContaining(['Position', 'FoV norm. position', 'Target', 'Direction', 'Up', 'Distance', 'Radius']),
    );
    expect(Object.keys(JSON.parse(f.mvs))).toEqual(['position', 'target', 'up']);
  });
});

describe("v5's state and the Export sections → the Export tab's sections", () => {
  it('v5 Save state (.molj) and Save session (.molx) with Save Options → Session & state (.molsj, .molsx)', async () => {
    const m = new ExportFilesModel(plugin, ports);
    // v5's options: the levels (canvas3d and interactivity the scene's), image (a thumbnail); no duration here (a snapshot's)
    m.session.set('include', ['data', 'scene']);
    m.session.set('name', 'My session');
    expect(await m.saveSession('tree')).toMatch(/\.molsj$/);
    const root = JSON.parse(new TextDecoder().decode(saved.at(-1)!.bytes)) as {
      params: Record<string, unknown>;
      children: { kind: string }[];
    };
    expect(root.params['duration-ms']).toBeUndefined();
    expect(saved.at(-1)!.name).toMatch(/^My-session/);
    expect(String(root.params.thumbnail)).toMatch(/^data:image\/png;base64,/);
    expect(root.children.map((c) => c.kind)).toEqual(expect.arrayContaining(['data', 'scene']));
    expect(root.children.map((c) => c.kind)).not.toContain('behaviors');
    // v5's play on load: not sent unless asked, then sent with Save (the file's story carries it: plugin › Session)
    const sent: Record<string, unknown>[] = [];
    const sub = plugin.events.command.subscribe((e) => void (e.id === 'session.save' && sent.push(e.args as never)));
    m.session.set('playOnLoad', true);
    m.session.set('thumbnail', false);
    await m.saveSession('tree');
    expect(JSON.parse(new TextDecoder().decode(saved.at(-1)!.bytes)).params.thumbnail).toBeUndefined();
    sub.unsubscribe();
    expect(sent.map((a) => a.playOnLoad)).toEqual([true]);
  });

  it('v5 model export (mmCIF, BinaryCIF) → Models', async () => {
    const m = new ExportFilesModel(plugin, ports);
    expect(await m.exportModels()).toBe('Saved 1CBS.cif');
    m.modelFormat.set('bcif');
    expect(await m.exportModels()).toBe('Saved 1CBS.bcif');
  });

  it('v5 geometry export (glTF, STL, OBJ, USDZ) → Geometry: not in this viewer (the geo-export extension’s)', () => {
    expect(plugin.commands.get('export.geometry')).toBeUndefined();
  });

  it('the sections, in their order: Image & animation, Camera, Session & state, Upload, Geometry, Models', () => {
    // the tab's order (export.test.tsx draws it); Animation only with an `export-output` part composed
    expect(image().mode.value).toBe('image');
    expect(outputsTitle([])).toBe('Image');
    expect(outputsTitle(['Animation'])).toBe('Image & animation');
  });
});
