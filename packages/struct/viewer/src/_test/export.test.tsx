/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State } from '@molstar/core/reactive';
import { flush, render } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import type { StructCommand, StructExtension, StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { resolvePlaces, type StructViewer } from '../index.js';
import {
  cameraFacts,
  clampCrop,
  convertPrint,
  dragCrop,
  ExportFilesModel,
  ExportImageModel,
  type ExportPorts,
} from '../views/export/export-model.js';
import { imageFormats, Preview } from '../views/export/export-panel.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The Export view (viewer › Export): its models in Node (the image's options, the camera's facts, the files' commands)
// and the tab in jsdom (its sections, the preview's crop, the footer). No canvas here: a run is the plugin's
// (`features/export/_test/`), the dry run's reason is what the footer greys Download with.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
const saved: StructFile[] = [];
const ports: ExportPorts = {
  save: (f) => void saved.push(f),
  copyText: async () => {},
};

beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
  await load1cbs(plugin);
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

describe('the image’s options (viewer › Export › Image)', () => {
  it('Resolution: a preset, Custom (px), Print (mm or in at a DPI); the footer’s line; a crop’s size', () => {
    const m = new ExportImageModel(plugin, ports);
    // the whole frame (Auto-crop off: a new export's is on)
    m.autoCrop.set(false);
    m.form.set('resolution', 'hd');
    expect(m.request.value.size).toBe('hd');
    expect(m.output.value).toBe('1280 × 720 px · PNG');
    m.form.set('resolution', 'custom');
    m.form.set('width', 800);
    expect(m.request.value.size).toEqual({ width: 800, height: 1080, unit: 'px' });
    m.form.set('resolution', 'print');
    expect(m.request.value.size).toEqual({ width: 180, height: 120, unit: 'mm', dpi: 300 });
    expect(m.output.value).toBe('2126 × 1417 px · PNG');
    // switching the unit converts the numbers: the same paper
    m.form.set('unit', 'in');
    expect(m.form.values.value).toMatchObject({ unit: 'in', printWidth: 7.09, printHeight: 4.72 });
    expect(m.request.value.size).toMatchObject({ unit: 'in' });
    expect((m.request.value.size as { width: number }).width).toBeCloseTo(180 / 25.4, 10);
    m.setCrop({ x: 0.5, y: 0, width: 0.5, height: 1 });
    expect(m.request.value.crop).toEqual({ x: 0.5, y: 0, width: 0.5, height: 1 });
    expect(m.output.value).toBe('1063 × 1417 px · PNG');
    m.autoCrop.set(true);
    expect(m.request.value.crop).toBe('auto');
    expect(m.output.value).toMatch(/^up to /);
  });

  it("the crop's Expand: a row of the shared frame; the request's crop carries it; the footer's size has it", () => {
    const m = new ExportImageModel(plugin, ports);
    expect(Object.keys(m.frameForm.values.value)).toContain('expand');
    expect(Object.keys(m.imageForm.values.value)).not.toContain('expand');
    // 0 by default: the request as before
    expect(m.request.value.crop).toBe('auto');
    m.form.set('resolution', 'hd');
    m.form.set('expand', 12);
    expect(m.request.value.crop).toEqual({ auto: true, expand: 12 });
    // a drawn box 640 × 360 at (640, 360): 12 px a side, cut at the frame's right and bottom edges
    m.setCrop({ x: 0.5, y: 0.5, width: 0.5, height: 0.5 });
    expect(m.request.value.crop).toEqual({ x: 0.5, y: 0.5, width: 0.5, height: 0.5, expand: 12 });
    expect(m.output.value).toBe('652 × 372 px · PNG');
    // no crop: the whole frame, nothing to expand
    m.resetCrop();
    expect(m.request.value.crop).toBeUndefined();
    expect(m.output.value).toBe('1280 × 720 px · PNG');
    m.dispose();
  });

  it('Expand is shown only with a crop: Auto-crop on or a box; hidden with the whole frame', () => {
    const m = new ExportImageModel(plugin, ports);
    const shown = () => m.frameForm.visible('expand').value;
    expect(shown()).toBe(true);
    m.setAutoCrop(false);
    expect(shown()).toBe(false);
    m.setCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 });
    expect(shown()).toBe(true);
    m.resetCrop();
    expect(shown()).toBe(false);
    m.dispose();
  });

  it('the region encoded, outlined where it is not the box moved: the box with its Expand; an animation’s region', () => {
    const m = new ExportImageModel(plugin, ports);
    m.form.set('resolution', 'hd');
    const box = { x: 0.25, y: 0.25, width: 0.5, height: 0.5 };
    m.setCrop(box);
    // the box itself is encoded: no second outline
    expect(m.encoded.value).toBeUndefined();
    m.form.set('expand', 64);
    expect(m.encoded.value?.x).toBeCloseTo(0.25 - 64 / 1280, 10);
    expect(m.encoded.value?.y).toBeCloseTo(0.25 - 64 / 720, 10);
    expect(m.encoded.value?.width).toBeCloseTo(0.5 + 128 / 1280, 10);
    // another output's region (an animation's fitted Auto-crop) while it is picked
    const region = { x: 0.1, y: 0.2, width: 0.6, height: 0.5 };
    plugin.models.export.setRegion(region);
    m.mode.set('video');
    expect(m.encoded.value).toEqual(region);
    // drawn on the preview: a quieter outline beside the dashed box
    const host = document.createElement('div');
    m.previewImage.set({ data: new Uint8Array(16), width: 2, height: 2, transparent: false });
    const dispose = render(() => <Preview model={m} image={new State<string | undefined>(undefined)} />, host);
    flush();
    const outline = host.querySelector<HTMLElement>('[data-export-encoded]');
    expect(outline?.getAttribute('style')).toBe('left: 10%; top: 20%; width: 60%; height: 50%');
    expect(host.querySelector('[data-export-crop]')).toBeTruthy();
    expect(styleText()).toMatch(/\[data-export-encoded\] \{[^}]*dotted/);
    plugin.models.export.setRegion(undefined);
    m.mode.set('image');
    m.form.set('expand', 0);
    flush();
    expect(host.querySelector('[data-export-encoded]')).toBeNull();
    dispose();
    m.dispose();
  });

  it('mm → in → mm keeps the pixels and the numbers: the exact size held, rounded only where shown', () => {
    const m = new ExportImageModel(plugin, ports);
    m.autoCrop.set(false);
    m.form.set('resolution', 'print');
    expect(m.output.value).toBe('2126 × 1417 px · PNG');
    m.form.set('unit', 'in');
    expect(m.output.value).toBe('2126 × 1417 px · PNG');
    // another field's edit does not take the shown (rounded) numbers
    m.form.set('dpi', 300);
    expect(m.output.value).toBe('2126 × 1417 px · PNG');
    m.form.set('unit', 'mm');
    expect(m.output.value).toBe('2126 × 1417 px · PNG');
    expect(m.form.values.value).toMatchObject({ printWidth: 180, printHeight: 120 });
    expect((m.request.value.size as { width: number }).width).toBeCloseTo(180, 10);
    // a side typed is taken as typed
    m.form.set('printWidth', 100);
    expect(m.request.value.size).toMatchObject({ width: 100, unit: 'mm' });
  });

  it('Format, quality, Transparent, Axes, Scale, Legend, Name: what reaches export.image', () => {
    const m = new ExportImageModel(plugin, ports);
    m.form.set('format', 'jpeg');
    m.form.set('quality', 0.8);
    m.form.set('transparent', true);
    m.form.set('axes', true);
    m.form.set('legend', true);
    m.form.set('name', 'figure 1');
    // JPEG has no alpha: Transparent is dropped
    expect(m.request.value).toEqual({
      size: 'viewport',
      crop: 'auto',
      format: 'jpeg',
      quality: 0.8,
      overlays: { axes: true, legend: true },
    });
    expect(m.fileName()).toBe('figure 1.jpg');
    m.form.set('format', 'webp');
    m.form.set('scale', true);
    expect(m.request.value).toMatchObject({ format: 'webp', transparent: true, overlays: { scale: true } });
  });

  it('past the bound: the footer says why and greys Download (the command’s rule, `export.image`’s dry run)', async () => {
    const m = new ExportImageModel(plugin, ports);
    m.form.set('resolution', 'custom');
    m.form.set('width', 16384);
    m.form.set('height', 16384);
    expect(m.reason.value).toMatch(/past the bound/);
    expect(m.output.value).toMatch(/past the bound/);
    m.form.set('width', 640);
    m.form.set('height', 480);
    expect(m.reason.value).toBeUndefined();
    // no view in Node: the command's dry run is blocked, and says so
    expect(await m.check()).toBe('No view is attached');
  });

  it('a crop reset and Transparent off reach the plugin’s request (its edit merges; the view’s request is whole)', () => {
    const m = new ExportImageModel(plugin, ports);
    m.setCrop({ x: 0.25, y: 0.25, width: 0.5, height: 0.5 });
    m.form.set('transparent', true);
    expect(plugin.models.export.request.value).toMatchObject({ crop: { x: 0.25 }, transparent: true });
    m.autoCrop.set(false);
    m.setCrop(undefined);
    m.form.set('transparent', false);
    expect(plugin.models.export.request.value.crop).toBeUndefined();
    expect(plugin.models.export.request.value.transparent).toBeUndefined();
    m.dispose();
  });

  it('a crop stays inside the frame; mm and inches convert both ways', () => {
    expect(clampCrop({ x: 0.9, y: -1, width: 0.5, height: 2 })).toEqual({ x: 0.5, y: 0, width: 0.5, height: 1 });
    expect(convertPrint({ width: 1, height: 2, unit: 'in', dpi: 300 }, 'mm')).toEqual({
      width: 25.4,
      height: 50.8,
      unit: 'mm',
      dpi: 300,
    });
  });

  it('the crop’s keys as the design has them: 1 frame px (Shift 10), Alt moves the right and bottom edges; ≥ minPx', () => {
    const m = new ExportImageModel(plugin, ports);
    // no view: the viewport is `config.camera.headlessSize`, 1024 × 768
    m.setCrop({ x: 0.25, y: 0.25, width: 0.5, height: 0.5 });
    m.nudge(1, 0);
    expect(m.crop.value!.x).toBeCloseTo(0.25 + 1 / 1024, 10);
    m.nudge(0, 10);
    expect(m.crop.value!.y).toBeCloseTo(0.25 + 10 / 768, 10);
    m.resizeCrop(10, -1);
    expect(m.crop.value).toMatchObject({ x: 0.25 + 1 / 1024 });
    expect(m.crop.value!.width).toBeCloseTo(0.5 + 10 / 1024, 10);
    expect(m.crop.value!.height).toBeCloseTo(0.5 - 1 / 768, 10);
    // never under `config.export.crop.minPx` (32) a side
    m.resizeCrop(-100_000, -100_000);
    expect(m.crop.value!.width).toBeCloseTo(32 / 1024, 10);
    expect(m.crop.value!.height).toBeCloseTo(32 / 768, 10);
    m.setCrop({ x: 0, y: 0, width: 0.001, height: 0.001 });
    expect(m.crop.value!.width).toBeCloseTo(32 / 1024, 10);
  });

  it('WebP offered only where the page encodes it; JPEG, JPEG HDR and PNG everywhere', () => {
    const page = (webp: boolean) =>
      ({
        createElement: () => ({
          toDataURL: (t: string) => (webp && t === 'image/webp' ? 'data:image/webp;x' : 'data:,'),
        }),
      }) as unknown as Document;
    expect(imageFormats(page(true))).toEqual(['png', 'jpeg', 'jpeg-hdr', 'webp']);
    expect(imageFormats(page(false))).toEqual(['png', 'jpeg', 'jpeg-hdr']);
    const m = new ExportImageModel(plugin, ports, { formats: imageFormats(page(false)) });
    const options = (m.form.params.format as { options: [string, string][] }).options.map(([f]) => f);
    expect(options).toEqual(['png', 'jpeg', 'jpeg-hdr']);
  });

  it('JPEG HDR: its headroom asked, no transparency, a .jpg of type image/jpeg', () => {
    const m = new ExportImageModel(plugin, ports);
    m.form.set('transparent', true);
    m.form.set('format', 'jpeg-hdr');
    m.form.set('headroom', 8);
    expect(m.request.value).toMatchObject({ format: 'jpeg-hdr', quality: 0.9, headroom: 8 });
    expect(m.request.value.transparent).toBeUndefined();
    expect(m.fileName()).toBe('molstar-image.jpg');
    m.form.set('format', 'png');
    expect(m.request.value.headroom).toBeUndefined();
  });

  it('Copy with no view: refused with the reason (the image path’s); nothing shown to copy by hand', async () => {
    const m = new ExportImageModel(plugin, ports);
    await expect(m.copy()).rejects.toThrow('No view is attached');
    expect(m.copyFallback.value).toBeUndefined();
  });
});

describe('the camera’s facts (viewer › Export › Camera)', () => {
  it('v5’s rows, and MolViewSpec’s camera (the position normalized by the field of view)', () => {
    const f = cameraFacts({
      position: [0, 0, 100],
      target: [0, 0, 0],
      up: [0, 1, 0],
      fov: 45,
      projection: 'perspective',
      radius: 20,
    });
    expect(f.rows.map(([k]) => k)).toEqual([
      'Position',
      'FoV norm. position',
      'Target',
      'Direction',
      'Up',
      'Distance',
      'Radius',
      'Field of view',
    ]);
    expect(f.rows.find(([k]) => k === 'Distance')?.[1]).toBe('100 Å');
    expect(JSON.parse(f.mvs)).toMatchObject({ target: [0, 0, 0], up: [0, 1, 0] });
  });
});

describe('the files (viewer › Export › Session & state, Upload, Models)', () => {
  it('the session, the state, the models: each its command, its file to the save port', async () => {
    const m = new ExportFilesModel(plugin, ports);
    saved.length = 0;
    // an archive's zip needs a stream jsdom's Blob lacks: the plugin's session tests write one
    expect(await m.saveSession('tree')).toMatch(/^Saved .*\.molsj$/);
    // Models' form: a Format select and a Selection switch
    m.models.set('format', 'bcif');
    expect(m.modelFormat.value).toBe('bcif');
    expect(await m.exportModels()).toBe('Saved 1CBS.bcif');
    expect(saved.map((f) => f.name.split('.').at(-1))).toEqual(['molsj', 'bcif']);
    m.models.set('selection', true);
    expect(m.modelSelection.value).toBe(true);
  });

  it('Geometry: none in this viewer', () => {
    const m = new ExportFilesModel(plugin, ports);
    expect(m.reason('export.geometry')).toBe('Not in this viewer');
    expect(m.reason('export.models')).toBeUndefined();
  });
});

describe('the footers’ reasons are live (the commands’ context)', () => {
  it('load, then clear: Models’ Export greys with “Nothing is loaded.” and back, without reopening', async () => {
    const m = new ExportFilesModel(plugin, ports);
    const models = m.reasonOf('export.models');
    expect(models.value).toBeUndefined();
    await openTab();
    const section = el.querySelector<HTMLElement>('[data-section="models"]')!;
    // opened unless open already (another test may have opened it: a shuffled order)
    const header = section.querySelector<HTMLButtonElement>('[aria-expanded]')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    const exportButton = () => [...section.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Export')!;
    expect(exportButton().getAttribute('aria-disabled')).not.toBe('true');
    try {
      expect((await plugin.commands.run('session.clear', { confirm: true })).ok).toBe(true);
      expect(models.value).toBe('Nothing is loaded.');
      flush();
      expect(exportButton().getAttribute('aria-disabled')).toBe('true');
    } finally {
      await load1cbs(plugin);
    }
    expect(models.value).toBeUndefined();
    flush();
    expect(exportButton().getAttribute('aria-disabled')).not.toBe('true');
  });
});

/** The Export tab open (each test opens it: files' tests share their order only by shuffle's chance). */
async function openTab() {
  await loadExportPanel();
  expect((await plugin.commands.run('view.export', {})).ok).toBe(true);
  // the tab's view asked for the chunk when it mounted: awaiting it again lands after its mount (not a race)
  await microtasks();
  await loadExportPanel();
  flush();
}

describe('the Export tab (viewer › Export)', () => {
  it('its sections in order; the preview with Auto-crop; the footer’s line, Copy and Download; a drag draws a crop', async () => {
    await openTab();
    const panel = el.querySelector<HTMLElement>('[data-section="image"]')!.parentElement!;
    expect([...panel.querySelectorAll(':scope > [data-section]')].map((s) => s.getAttribute('data-section'))).toEqual([
      'image',
      'camera',
      'session',
      'geometry',
      'models',
    ]);
    const image = el.querySelector<HTMLElement>('[data-section="image"]')!;
    const preview = image.querySelector<HTMLElement>('[data-export-preview]')!;
    // the tab lives through the file's tests (its model too): back to a new export's Auto-crop first (a new export's
    // default is the model's test, "a new export: Auto-crop on")
    const autoOff = () =>
      [...image.querySelectorAll<HTMLButtonElement>('[data-export-crop-controls] button')].find(
        (b) => b.textContent?.trim() === 'Auto-crop Off',
      );
    if (autoOff()) {
      autoOff()!.click();
      flush();
    }
    expect(image.querySelector('[data-export-crop-controls] button')?.textContent).toBe('Auto-crop On');
    const buttons = [...image.querySelectorAll('button')].map((b) => b.textContent?.trim());
    expect(buttons).toContain('Copy');
    expect(buttons).toContain('Download');
    expect(image.textContent).toMatch(/× \d+ px · PNG/);
    // a drag on the preview with no crop starts a box (jsdom has no layout: a fixed rect)
    preview.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const at = (type: string, x: number, y: number) =>
      preview.dispatchEvent(new MouseEvent(type, { clientX: x, clientY: y, bubbles: true }) as PointerEvent);
    at('pointerdown', 10, 20);
    at('pointermove', 60, 70);
    at('pointerup', 60, 70);
    flush();
    const crop = preview.querySelector<HTMLElement>('[data-export-crop]')!;
    expect(crop.getAttribute('style')).toBe('left: 10%; top: 20%; width: 50%; height: 50%');
    preview.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
    expect(preview.querySelector('[data-export-crop]')).toBeNull();
  });

  it('the camera’s rows: a value cut fades with its whole text a tooltip (`data-tip-overflow`, no native title)', async () => {
    await openTab();
    const camera = el.querySelector<HTMLElement>('[data-section="camera"]')!;
    if (!camera.querySelector('[data-export-camera]')) camera.querySelector<HTMLButtonElement>('button')!.click();
    flush();
    const values = [...camera.querySelectorAll('[data-export-camera] dd')];
    expect(values.length).toBeGreaterThan(5);
    for (const dd of values) {
      expect(dd.hasAttribute('data-tip-overflow')).toBe(true);
      expect(dd.hasAttribute('title')).toBe(false);
    }
  });

  it('the session form: a labelled Name, no Duration and no shortcut, a line pointing to Snapshots (viewer › Export › Session & state)', async () => {
    await openTab();
    const session = el.querySelector<HTMLElement>('[data-section="session"]')!;
    const header = session.querySelector<HTMLButtonElement>('[aria-expanded]')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    // the first field is a labelled row of the form, as the rest
    expect(session.querySelector('input[aria-label="Name"]')).toBeNull();
    expect(session.querySelector('[data-field]')!.textContent).toContain('Name');
    expect(session.textContent).not.toMatch(/Duration/);
    expect(session.textContent).not.toMatch(/mod\+S/i);
    expect(session.textContent).toMatch(/Snapshots/);
  });

  it('no state server in this viewer (no Upload); Geometry says why it is not here', async () => {
    await openTab();
    expect(el.querySelector('[data-section="upload"]')).toBeNull();
    expect(el.textContent).not.toMatch(/state server/i);
    const geometry = el.querySelector<HTMLElement>('[data-section="geometry"]')!;
    geometry.querySelector<HTMLButtonElement>('button')!.click();
    flush();
    expect(geometry.textContent).toMatch(/geo-export extension/);
  });
});

describe('the crop resizes by its edges and corners, moves by a drag inside (viewer › Export › Image)', () => {
  const min = { x: 0.1, y: 0.1 };
  const c = { x: 0.2, y: 0.2, width: 0.5, height: 0.5 };

  it('`dragCrop`: an edge or a corner moves, the opposite ones stay; kept inside the frame and ≥ the minimum', () => {
    const close = (a: object, b: Record<string, number>) => {
      for (const [k, v] of Object.entries(b)) expect((a as Record<string, number>)[k], k).toBeCloseTo(v, 10);
    };
    // the other axis exactly as it was
    close(dragCrop(c, 'e', 0.1, 0.3, min), { x: 0.2, y: 0.2, width: 0.6, height: 0.5 });
    expect(dragCrop(c, 'e', 0.1, 0.3, min).height).toBe(0.5);
    const nw = dragCrop(c, 'nw', -0.1, 0.1, min);
    expect(nw.x).toBeCloseTo(0.1, 10);
    expect(nw.y).toBeCloseTo(0.3, 10);
    expect(nw.x + nw.width).toBeCloseTo(0.7, 10);
    expect(nw.y + nw.height).toBeCloseTo(0.7, 10);
    // past the frame: stops at it; past the opposite edge: stops at the minimum
    close(dragCrop(c, 'se', 5, 5, min), { x: 0.2, y: 0.2, width: 0.8, height: 0.8 });
    const tiny = dragCrop(c, 'w', 5, 0, min);
    expect(tiny.width).toBeCloseTo(0.1, 10);
    expect(tiny.x + tiny.width).toBeCloseTo(0.7, 10);
    close(dragCrop(c, 'move', 1, -1, min), { x: 0.5, y: 0, width: 0.5, height: 0.5 });
  });

  /** The preview's surface with a fixed rect (jsdom has no layout), a drag's events, the crop's style. */
  async function preview() {
    await openTab();
    const surface = el.querySelector<HTMLElement>('[data-section="image"] [data-export-preview]')!;
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const fire = (target: Element, type: string, x: number, y: number) => {
      const e = new MouseEvent(type, { clientX: x, clientY: y, bubbles: true, cancelable: true });
      target.dispatchEvent(e);
      flush();
      return e;
    };
    const drag = (target: Element, from: [number, number], to: [number, number]) => {
      const down = fire(target, 'pointerdown', ...from);
      fire(surface, 'pointermove', ...to);
      fire(surface, 'pointerup', ...to);
      return down;
    };
    const crop = () => surface.querySelector<HTMLElement>('[data-export-crop]');
    const handle = (h: string) => crop()!.querySelector<HTMLElement>(`[data-export-handle="${h}"]`)!;
    return { surface, drag, crop, handle };
  }

  it('a drag draws the box; its corner and edge handles resize it, a drag inside moves it, the keys still work', async () => {
    const { surface, drag, crop, handle } = await preview();
    drag(surface, [20, 20], [60, 60]);
    expect(crop()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 40%; height: 40%');
    expect(
      [...crop()!.querySelectorAll('[data-export-handle]')].map((h) => h.getAttribute('data-export-handle')),
    ).toEqual(['nw', 'n', 'ne', 'e', 'se', 's', 'sw', 'w']);
    // the bottom-right corner, then the left edge
    drag(handle('se'), [60, 60], [80, 70]);
    expect(crop()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 60%; height: 50%');
    drag(handle('w'), [20, 40], [10, 90]);
    expect(crop()!.getAttribute('style')).toBe('left: 10%; top: 20%; width: 70%; height: 50%');
    // inside: moved, kept inside the frame
    drag(surface, [40, 40], [90, 40]);
    expect(crop()!.getAttribute('style')).toBe('left: 30%; top: 20%; width: 70%; height: 50%');
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowLeft', shiftKey: true, bubbles: true }));
    flush();
    expect(crop()!.getAttribute('style')).toMatch(/^left: 29\.\d+%/);
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
    expect(crop()).toBeNull();
  });

  it('a pointercancel ends the drag: later moves change nothing', async () => {
    const { surface, drag, crop } = await preview();
    drag(surface, [20, 20], [60, 60]);
    const was = crop()!.getAttribute('style');
    const fire = (type: string, x: number) =>
      surface.dispatchEvent(new MouseEvent(type, { clientX: x, clientY: x, bubbles: true, cancelable: true }));
    fire('pointerdown', 40);
    fire('pointercancel', 40);
    fire('pointermove', 70);
    flush();
    expect(crop()!.getAttribute('style')).toBe(was);
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
  });

  it('dragging Auto-crop’s box makes it a drawn one (one state for the crop: Auto off)', async () => {
    const { surface, drag, crop, handle } = await preview();
    const m = new ExportImageModel(plugin, ports);
    m.dragCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 }, 'n', 0, 0.1);
    expect(m.autoCrop.value).toBe(false);
    expect(m.crop.value!.y).toBeCloseTo(0.2, 10);
    expect(m.crop.value!.height).toBeCloseTo(0.4, 10);
    m.dispose();
    drag(surface, [10, 10], [50, 50]);
    drag(handle('ne'), [50, 10], [70, 30]);
    expect(crop()!.getAttribute('style')).toBe('left: 10%; top: 30%; width: 60%; height: 20%');
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
  });

  it('no “selected” tint: a press takes no selection (its default prevented, the preview unselectable)', async () => {
    const { surface, drag, handle } = await preview();
    const down = drag(surface, [20, 20], [50, 50]);
    expect(down.defaultPrevented).toBe(true);
    expect(drag(handle('se'), [50, 50], [60, 60]).defaultPrevented).toBe(true);
    expect(document.getSelection()?.toString() ?? '').toBe('');
    const rule = styleText().match(/\[data-export-preview\] \{[^}]*\}/)?.[0] ?? '';
    expect(rule).toMatch(/user-select: none/);
    expect(rule).toMatch(/-webkit-tap-highlight-color: transparent/);
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
  });
});

describe('the preview’s focus (viewer › Export › Image)', () => {
  it('no stop in the tab order before its first picture (0 × 0); once it has one, focusable and a press focuses it', () => {
    const m = new ExportImageModel(plugin, ports);
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <Preview model={m} image={new State<string | undefined>(undefined)} />, host);
    const surface = host.querySelector<HTMLElement>('[data-export-preview]')!;
    expect(surface.hasAttribute('tabindex')).toBe(false);
    m.previewImage.set({ data: new Uint8Array(16), width: 2, height: 2, transparent: false });
    flush();
    expect(surface.getAttribute('tabindex')).toBe('0');
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    surface.dispatchEvent(new MouseEvent('pointerdown', { clientX: 10, clientY: 10, bubbles: true, cancelable: true }));
    surface.dispatchEvent(new MouseEvent('pointerup', { clientX: 10, clientY: 10, bubbles: true, cancelable: true }));
    expect(document.activeElement).toBe(surface);
    dispose();
    host.remove();
    m.dispose();
  });
});

describe("the crop, v5's model (viewer › Export › Image, Crop)", () => {
  /** The model's crop as one read: the switch, the box exported, Reset crop's offer; and the request's writes. */
  function crop(m: ExportImageModel) {
    const writes: unknown[] = [];
    const sub = m.request.subscribe((r) => writes.push(r.crop));
    const read = () => ({ auto: m.autoCrop.value, crop: m.request.value.crop, reset: m.cropped.value });
    /** One action: the state after it, and that it was one step (one write of the request). */
    const step = (f: () => void) => {
      writes.length = 0;
      f();
      expect(writes, 'one step').toHaveLength(1);
      return read();
    };
    return { read, step, dispose: () => sub.unsubscribe() };
  }

  it('every transition: on → off (the whole frame), Crop, a drag, Reset crop, back on; each one step', async () => {
    const m = new ExportImageModel(plugin, ports);
    const c = crop(m);
    // a new export: Auto-crop on, every render cropping to its content; no Reset crop
    expect(c.read()).toEqual({ auto: true, crop: 'auto', reset: false });
    expect(m.output.value).toMatch(/^up to \d+ × \d+ px · PNG$/);
    // on → off: the whole frame (v5 resets the crop as it turns off)
    expect(c.step(() => m.setAutoCrop(false))).toEqual({ auto: false, crop: undefined, reset: false });
    // Crop: once, the content's box (a settled preview's), a manual box; Reset crop offered
    const box = { x: 0.2, y: 0.1, width: 0.5, height: 0.6 };
    expect(c.step(() => m.setCrop(box))).toEqual({ auto: false, crop: box, reset: true });
    // a drag: the box shown moved by its handle, a manual crop
    const dragged = c.step(() => m.dragCrop(box, 'e', 0.1, 0));
    expect(dragged.auto).toBe(false);
    expect((dragged.crop as typeof box).width).toBeCloseTo(0.6, 10);
    expect(dragged.reset).toBe(true);
    // Reset crop: the whole frame, Auto-crop stays off, Reset crop gone
    expect(c.step(() => m.resetCrop())).toEqual({ auto: false, crop: undefined, reset: false });
    // back on: the content's box again (the box drawn before gone)
    m.setCrop(box);
    expect(c.step(() => m.setAutoCrop(true))).toEqual({ auto: true, crop: 'auto', reset: false });
    expect(m.crop.value).toBeUndefined();
    // a drag on Auto-crop's box: a manual crop (Auto-crop off), one step
    const fromAuto = c.step(() => m.dragCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 }, 'n', 0, 0.1));
    expect(fromAuto.auto).toBe(false);
    expect((fromAuto.crop as typeof box).y).toBeCloseTo(0.2, 10);
    // a box that is the whole frame is none: no Reset crop to offer
    expect(c.step(() => m.setCrop({ x: 0, y: 0, width: 1, height: 1 }))).toEqual({
      auto: false,
      crop: undefined,
      reset: false,
    });
    c.dispose();
    m.dispose();
  });

  it('Crop and Auto-crop compare against the background drawn (a light theme’s shown white), never the look’s', async () => {
    const m = new ExportImageModel(plugin, ports);
    m.setAutoCrop(false);
    // a dark square in the middle of a white frame: the canvas shows white over the look's black
    await plugin.commands.run('canvas.set-shown-background', { color: 0xffffff });
    const w = 40;
    const data = new Uint8Array(w * w * 4).fill(255);
    for (let y = 10; y < 30; y++) for (let x = 10; x < 30; x++) data.set([20, 60, 40, 255], (y * w + x) * 4);
    m.previewImage.set({ data, width: w, height: w, transparent: false });
    plugin.models.export.setPreview('settled');
    try {
      expect(await m.cropToContent()).toBe(true);
      const box = m.crop.value!;
      // the square and v5's tenth around it, not the whole frame
      expect(box.width).toBeLessThan(0.7);
      expect(box.x).toBeGreaterThan(0.15);
      m.setAutoCrop(true);
      plugin.models.export.setPreview('settled');
      expect(m.autoBox.value!.width).toBeLessThan(0.7);
    } finally {
      await plugin.commands.run('canvas.set-shown-background', { color: null });
      m.dispose();
    }
  });

  it('Crop: once, the settled preview’s content with v5’s tenth around it; Auto-crop off, the box the one exported', async () => {
    // the content is found against the background drawn: the look's black, no shown one another test left
    await plugin.commands.run('canvas.set-shown-background', { color: null });
    const m = new ExportImageModel(plugin, ports);
    m.setAutoCrop(false);
    // a picture: a bright square in the middle of a black frame
    const w = 40;
    const data = new Uint8Array(w * w * 4);
    for (let y = 10; y < 30; y++) for (let x = 10; x < 30; x++) data.set([255, 255, 255, 255], (y * w + x) * 4);
    m.previewImage.set({ data, width: w, height: w, transparent: false } as never);
    plugin.models.export.setPreview('settled');
    expect(await m.cropToContent()).toBe(true);
    const box = m.crop.value!;
    expect(m.autoCrop.value).toBe(false);
    expect(m.cropped.value).toBe(true);
    expect(box.x).toBeLessThan(10 / w);
    expect(box.x + box.width).toBeGreaterThan(30 / w);
    expect(m.request.value.crop).toEqual(box);
    m.dispose();
  });

  it('the tab: the controls a row under the well, never over the picture; the switch, Crop and Reset crop agree', async () => {
    await openTab();
    const image = el.querySelector<HTMLElement>('[data-section="image"]')!;
    const surface = image.querySelector<HTMLElement>('[data-export-preview]')!;
    const row = image.querySelector<HTMLElement>('[data-export-crop-controls]')!;
    // outside the picture (and its well), after it
    expect(surface.contains(row)).toBe(false);
    expect(surface.closest('[data-export-well]')!.contains(row)).toBe(false);
    expect(
      surface.closest('[data-export-well]')!.compareDocumentPosition(row) & Node.DOCUMENT_POSITION_FOLLOWING,
    ).toBeTruthy();
    expect(row.getAttribute('role')).toBe('toolbar');
    const rowRule = styleText().match(/\[data-export-crop-controls\] \{[^}]*\}/)?.[0] ?? '';
    expect(rowRule).not.toMatch(/position: absolute/);
    // the picture centred in its well
    const well = styleText().match(/\[data-export-well\] \{[^}]*\}/)?.[0] ?? '';
    expect(well).toMatch(/justify-content: center/);
    expect(well).toMatch(/align-items: center/);
    const buttons = () => [...row.querySelectorAll<HTMLButtonElement>('button')];
    const named = (t: string) => buttons().find((b) => b.textContent?.trim() === t);
    const labels = () => buttons().map((b) => b.textContent?.trim());
    const press = (t: string) => {
      named(t)!.click();
      flush();
    };
    // the tab lives through the file's tests (its model too): back to a new export's state first
    if (named('Auto-crop Off')) press('Auto-crop Off');
    expect(labels()).toEqual(['Auto-crop On']);
    expect(named('Auto-crop On')!.getAttribute('aria-pressed')).toBe('true');
    // off: the whole frame, Crop offered, no Reset crop (the box is the whole frame)
    press('Auto-crop On');
    expect(labels()).toEqual(['Auto-crop Off', 'Crop']);
    expect(named('Auto-crop Off')!.getAttribute('aria-pressed')).toBe('false');
    expect(surface.querySelector('[data-export-crop]')).toBeNull();
    // a drag: a manual box, Reset crop offered
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    for (const [type, x] of [
      ['pointerdown', 10],
      ['pointermove', 60],
      ['pointerup', 60],
    ] as const)
      surface.dispatchEvent(new MouseEvent(type, { clientX: x, clientY: x, bubbles: true, cancelable: true }));
    flush();
    expect(labels()).toEqual(['Auto-crop Off', 'Crop', 'Reset crop']);
    expect(surface.querySelector('[data-export-crop]')).toBeTruthy();
    // Reset crop: the whole frame, the box gone, Auto-crop still off
    press('Reset crop');
    expect(labels()).toEqual(['Auto-crop Off', 'Crop']);
    expect(surface.querySelector('[data-export-crop]')).toBeNull();
    // back on: Crop and Reset crop gone
    press('Auto-crop Off');
    expect(labels()).toEqual(['Auto-crop On']);
  });
});

describe('the section ready for Animation: an `export-output` part (viewer › Export › Image)', () => {
  it('`offerOutputs`: a picked output no longer offered goes back to the image (the request’s output too)', () => {
    const m = new ExportImageModel(plugin, ports);
    m.mode.set('stub.animation');
    expect(plugin.models.export.request.value.output).toBe('animation');
    m.offerOutputs(['stub.animation']);
    expect(m.mode.value).toBe('stub.animation');
    m.offerOutputs([]);
    expect(m.mode.value).toBe('image');
    expect(plugin.models.export.request.value.output).toBe('image');
    m.dispose();
  });

  it('resolved as a section of its own place', () => {
    const view = { mount: () => () => {} };
    const places = resolvePlaces({
      places: [{ place: 'export-output', id: 'stub.animation', label: 'Animation', view }],
    });
    expect(places.sections.map((s) => [s.place, s.id])).toEqual([['export-output', 'stub.animation']]);
  });

  it('none: "Image", no switch; a stub output: "Image & animation" with Image | Animation, the frame shared, each its own options', async () => {
    await openTab();
    const image = () => el.querySelector<HTMLElement>('[data-section="image"]')!;
    const switchOf = () => image().querySelector('[aria-label="Output"]');
    expect(image().textContent).toContain('Image');
    expect(image().textContent).not.toContain('Image & animation');
    expect(switchOf()).toBeNull();
    let frameGiven: unknown;
    const undo = viewer.shell.registerSections([
      {
        id: 'stub.animation',
        slot: 'export-output',
        title: 'Animation',
        render: {
          mount(host: HTMLElement, ctx: { exportFrame?: unknown }) {
            frameGiven = ctx.exportFrame;
            const p = document.createElement('p');
            p.setAttribute('data-stub-output', '');
            p.textContent = 'The animation’s options';
            host.append(p);
            return () => p.remove();
          },
        },
      },
    ]);
    try {
      flush();
      expect(image().textContent).toContain('Image & animation');
      const options = () => [...switchOf()!.querySelectorAll<HTMLElement>('[role="radio"], button')];
      expect(options().map((o) => o.textContent?.trim())).toEqual(['Image', 'Animation']);
      // an icon and a label on each, as the other strips (Color's Kind, Scene's Type)
      expect(options().every((o) => o.querySelector('svg'))).toBe(true);
      expect(image().querySelector('[data-export-preview]')).not.toBeNull();
      const text = () => image().textContent ?? '';
      for (const row of ['Resolution', 'Axes', 'Legend', 'Format', 'Name']) expect(text()).toContain(row);
      // the shared frame (viewer › Export, Outputs): the preview, its crop, Resolution, Axes, Scale, Legend kept; the
      // image's own rows (Format, Name) and its footer replaced by the output's view
      options()[1].click();
      flush();
      expect(image().querySelector('[data-stub-output]')).not.toBeNull();
      expect(image().querySelector('[data-export-preview]')).not.toBeNull();
      // the frame's rows handed to the output, to draw on its own form's columns
      expect((frameGiven as { values?: { value: object } })?.values?.value).toHaveProperty('resolution');
      expect(frameGiven).not.toHaveProperty('values.value.format');
      for (const row of ['Format', 'Name', 'Download']) expect(text()).not.toContain(row);
      options()[0].click();
      flush();
      expect(image().querySelector('[data-stub-output]')).toBeNull();
      expect(image().querySelector('[data-export-preview]')).not.toBeNull();
      expect(text()).toContain('Format');
      // `view.export { output }`: the output picked (the command menu's "Export a video…")
      expect((await plugin.commands.run('view.export' as never, { output: 'stub.animation' } as never)).ok).toBe(true);
      flush();
      expect(image().querySelector('[data-stub-output]')).not.toBeNull();
      // picked, then the part goes: back to the image, the plugin's request too
      options()[1].click();
      flush();
      expect(plugin.models.export.request.value.output).toBe('animation');
    } finally {
      undo();
      flush();
    }
    expect(image().querySelector('[data-export-preview]')).not.toBeNull();
    expect(plugin.models.export.request.value.output).toBe('image');
    expect(switchOf()).toBeNull();
    expect(image().textContent).not.toContain('Image & animation');
  });
});

describe('the author’s look: Models as a form, Camera without the viewport file (viewer › Export)', () => {
  const open = (id: string) => {
    const section = el.querySelector<HTMLElement>(`[data-section="${id}"]`)!;
    const header = section.querySelector<HTMLButtonElement>('[aria-expanded]')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    return section;
  };

  it('Models: a labelled Format select and a Selection switch, no segmented strips; Export at the foot', async () => {
    await openTab();
    const models = open('models');
    expect(models.querySelector('[role="radiogroup"]')).toBeNull();
    expect(models.querySelector('[aria-haspopup="listbox"]')?.textContent).toContain('mmCIF');
    expect(models.textContent).toContain('Format');
    expect(models.textContent).toContain('Selection');
    expect(models.querySelector('[role="switch"], input[type="checkbox"]')).not.toBeNull();
    expect([...models.querySelectorAll('button')].map((b) => b.textContent?.trim())).toContain('Export');
  });

  it('Camera: the facts and Copy MVS camera; no Save viewport, no Load viewport', async () => {
    await openTab();
    const camera = open('camera');
    const words = [...camera.querySelectorAll('button')].map((b) => b.textContent?.trim());
    expect(words).toContain('Copy MVS camera');
    expect(camera.textContent).not.toMatch(/Save viewport|Load viewport/);
    expect(camera.querySelector('input[type="file"]')).toBeNull();
  });
});

describe('the preview pauses while Export › Image is hidden (viewer › Export › Image)', () => {
  it('another tab: the preview stops watching; Export again: it watches again (one render)', async () => {
    await openTab();
    const original = ExportImageModel.prototype.watch;
    const stops = vi.fn();
    const watch = vi.spyOn(ExportImageModel.prototype, 'watch').mockImplementation(function (this: ExportImageModel) {
      const stop = original.call(this);
      return () => {
        stops();
        stop();
      };
    });
    try {
      await plugin.commands.run('view.open' as never, { view: 'core.tab.history' } as never);
      await microtasks();
      await openTab();
      expect(watch).toHaveBeenCalledTimes(1);
      expect(stops).not.toHaveBeenCalled();
      await plugin.commands.run('view.open' as never, { view: 'core.tab.history' } as never);
      await microtasks();
      expect(stops).toHaveBeenCalledTimes(1);
    } finally {
      watch.mockRestore();
      await openTab();
    }
  });
});

describe('the Export tab left and shown again', () => {
  it('the camera’s rows are drawn again (an open section; a view paused and resumed draws its reactive children anew)', async () => {
    await openTab();
    const camera = () => el.querySelector<HTMLElement>('[data-section="camera"]')!;
    const header = camera().querySelector<HTMLButtonElement>('button')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    expect(camera().querySelectorAll('[data-export-camera] dd').length).toBeGreaterThan(5);
    await plugin.commands.run('view.open' as never, { view: 'core.tab.history' } as never);
    await microtasks();
    await openTab();
    flush();
    expect(camera().querySelectorAll('[data-export-camera] dd').length).toBeGreaterThan(5);
  });
});

describe('Geometry with an exporter composed: a labelled Format select (ui styles §5, when a strip fits)', () => {
  // a stand-in of the geo-export extension's command: only its presence draws the section's form
  const stub: StructExtension = {
    id: 'test-geometry',
    title: 'Geometry, for the test',
    version: '1',
    commands: () => [
      {
        id: 'export.geometry',
        title: 'Export geometry',
        category: 'Export',
        effect: 'output',
        params: () => ({
          format: PD.Select('glb', [
            ['glb', 'glTF'],
            ['stl', 'STL'],
            ['obj', 'OBJ'],
            ['usdz', 'USDZ'],
          ]),
        }),
        run: async (args: object) => {
          runs.push(args);
          return { data: { name: 'x.stl', bytes: new Uint8Array(), type: 'model/stl' } };
        },
      } as StructCommand<object, StructFile>,
    ],
  };
  const runs: object[] = [];
  let other: StructPlugin;
  let mounted: Awaited<ReturnType<typeof mountViewer>>;
  beforeAll(async () => {
    other = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, extensions: [stub] });
    mounted = await mountViewer(other);
  });
  afterAll(async () => {
    await mounted?.close();
    await other?.dispose();
  });

  it('a format picked once: a select, never a strip; a pick sets the format', async () => {
    await loadExportPanel();
    expect((await other.commands.run('view.export', {})).ok).toBe(true);
    await microtasks();
    await loadExportPanel();
    flush();
    const section = mounted.el.querySelector<HTMLElement>('[data-section="geometry"]')!;
    const header = section.querySelector<HTMLButtonElement>('[aria-expanded]')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    expect(section.querySelector('[role="radiogroup"]')).toBeNull();
    const field = section.querySelector<HTMLButtonElement>('[aria-haspopup="listbox"]')!;
    expect(field.textContent).toContain('glTF');
    expect(section.textContent).toContain('Format');
    field.click();
    flush();
    [...document.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent === 'STL')!.click();
    flush();
    expect(field.textContent).toContain('STL');
    // Export runs the extension's command with the format picked
    const exportButton = [...section.querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Export',
    )!;
    exportButton.click();
    await other.settle();
    await microtasks();
    expect(runs).toEqual([expect.objectContaining({ format: 'stl' })]);
  });
});
