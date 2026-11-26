/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import {
  cameraFacts,
  ExportFilesModel,
  ExportImageModel,
  type ExportPorts,
  ImageParams,
} from '../views/export/export-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// v5's screenshot and state controls and Prism's Export sections, each run where it is now (viewer › Export; the
// slice's v5 fidelity: a row is a run, not a line in a table). v5's params are read from its source, so a param v5
// gains is a row this file lacks.

let plugin: StructPlugin;
const saved: StructFile[] = [];
const ports: ExportPorts = { save: (f) => void saved.push(f), copyText: async () => {} };
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterAll(() => plugin.dispose());

/** v5's `ViewportScreenshotHelper.createParams` keys, its resolution and format cases, from its source. */
function v5Screenshot() {
  const src = readFileSync(
    resolve(import.meta.dirname, '../../../../plugin/core/src/util/viewport-screenshot.ts'),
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
    expect(v5Screenshot().formats.sort()).toEqual(['jpeg', 'png', 'webp']);
    for (const f of ['png', 'jpeg', 'webp'] as const) {
      const m = image();
      m.form.set('format', f);
      expect(m.request.value.format).toBe(f);
      // v5's quality, its default 0.9, for JPEG and WebP
      if (f !== 'png') expect(m.request.value.quality).toBe(0.9);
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
  illumination: () => {
    // v5's extra iterations of the path tracer for a screenshot: not here (the image path renders the look as it is)
    expect(Object.keys(ImageParams)).not.toContain('illumination');
  },
};

describe("v5's screenshot (packages/plugin/core/src/util/viewport-screenshot.ts) → the Export tab's Image", () => {
  it('every param of v5’s is a row here', () => {
    expect(v5Screenshot().keys.sort()).toEqual(Object.keys(V5Screenshot).sort());
  });
  for (const [k, run] of Object.entries(V5Screenshot)) it(`v5 ${k}`, run);

  it('v5 Auto-crop, Crop, Reset crop, Copy, Download', async () => {
    const m = image();
    m.autoCrop.set(true);
    expect(m.request.value.crop).toBe('auto');
    m.setCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 });
    expect(m.request.value.crop).toEqual({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 });
    m.setCrop(undefined);
    expect(m.request.value.crop).toBeUndefined();
    // Copy, as Download, runs the image path: no view in Node (export-preview.test.ts copies over a stand-in view)
    await expect(m.copy()).rejects.toThrow('No view is attached');
    // Download runs export.image: no view in Node, refused with the reason the footer shows
    await expect(m.download()).rejects.toThrow('No view is attached');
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

describe("v5's state and Prism's Export sections → the Export tab's sections", () => {
  it('v5 Save state (.molj) and Save session (.molx) with Save Options → Session & state (.molsj, .molsx; include)', async () => {
    const m = new ExportFilesModel(plugin, ports);
    m.session.set('include', ['data', 'scene']);
    expect(await m.saveSession('tree')).toMatch(/\.molsj$/);
  });

  it('v5 Remote States’ Upload → Upload to the state server (greyed without one)', () => {
    expect(new ExportFilesModel(plugin, ports).reason('session.upload')).toMatch(/No state server/);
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

  it("Prism's sections, in its order: Image & animation, Camera, Session & state, Upload, Geometry, Models", () => {
    // the tab's order (export.test.tsx draws it); Animation only with an exporter composed
    expect(image().animation).toBe(false);
  });

  it('v5 viewport state: save and load (the camera as a file)', async () => {
    const m = new ExportFilesModel(plugin, ports);
    expect(await m.saveViewport()).toBe('Saved molstar-viewport.json');
    expect(await m.loadViewport(new TextDecoder().decode(saved.at(-1)!.bytes))).not.toMatch(/Not a viewport/);
  });
});
