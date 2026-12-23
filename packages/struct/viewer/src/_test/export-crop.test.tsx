/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { State } from '@molstar/core/reactive';
import { flush, flushFrame, render } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import { dragCrop } from '@molstar/ui/picture/crop-box';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type StructViewer } from '../index.js';
import { ExportImageModel, type ExportPorts } from '../views/export/export-model.js';
import { Preview } from '../views/export/export-panel.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The Export view's crop (viewer › Export › Image): the box's drag, its handles and keys, the preview's focus, v5's
// Auto-crop and Crop, the crop's Expand and the region encoded outlined. No canvas here: a run is the plugin's
// (`features/export/_test/`).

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

/** The Export tab open (each test opens it: files' tests share their order only by shuffle's chance). */
async function openTab() {
  await loadExportPanel();
  expect((await plugin.commands.run('view.export', {})).ok).toBe(true);
  // the tab's view asked for the chunk when it mounted: awaiting it again lands after its mount (not a race)
  await microtasks();
  await loadExportPanel();
  flush();
}

describe('the crop’s Expand and the region encoded (viewer › Export › Image)', () => {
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
    m.mode.set('video');
    plugin.models.export.setRegion(region);
    expect(m.encoded.value).toEqual(region);
    // drawn on the preview: a quieter outline beside the dashed box
    const host = document.createElement('div');
    m.previewImage.set({ data: new Uint8Array(16), width: 2, height: 2, transparent: false });
    const dispose = render(() => <Preview model={m} image={new State<string | undefined>(undefined)} />, host);
    flush();
    const outline = host.querySelector<HTMLElement>('[data-export-encoded]');
    expect(outline?.getAttribute('style')).toBe('left: 10%; top: 20%; width: 60%; height: 50%');
    expect(host.querySelector('[data-crop-box]')).toBeTruthy();
    expect(styleText()).toMatch(/\[data-export-encoded\] \{[^}]*dotted/);
    // another output picked (the image): the region goes, the picked one writes its own
    m.mode.set('image');
    expect(plugin.models.export.region.value).toBeUndefined();
    m.form.set('expand', 0);
    flush();
    expect(host.querySelector('[data-export-encoded]')).toBeNull();
    dispose();
    m.dispose();
  });
});

describe('the crop resizes by its edges and corners, moves by a drag inside (viewer › Export › Image)', () => {
  /** The preview's surface with a fixed rect (jsdom has no layout), a drag's events, the crop's style. */
  async function preview() {
    await openTab();
    const surface = el.querySelector<HTMLElement>('[data-section="image"] [data-export-preview]')!;
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const fire = (target: Element, type: string, x: number, y: number) => {
      const e = new MouseEvent(type, {
        clientX: x,
        clientY: y,
        buttons: type === 'pointerup' ? 0 : 1,
        bubbles: true,
        cancelable: true,
      });
      target.dispatchEvent(e);
      flushFrame();
      return e;
    };
    const drag = (target: Element, from: [number, number], to: [number, number]) => {
      const down = fire(target, 'pointerdown', ...from);
      fire(surface, 'pointermove', ...to);
      fire(surface, 'pointerup', ...to);
      return down;
    };
    const crop = () => surface.querySelector<HTMLElement>('[data-crop-box]');
    const handle = (h: string) => crop()!.querySelector<HTMLElement>(`[data-crop-handle="${h}"]`)!;
    return { surface, drag, crop, handle };
  }

  it('a drag draws the box; its corner and edge handles resize it, a drag inside moves it, the keys still work', async () => {
    const { surface, drag, crop, handle } = await preview();
    drag(surface, [20, 20], [60, 60]);
    expect(crop()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 40%; height: 40%');
    expect([...crop()!.querySelectorAll('[data-crop-handle]')].map((h) => h.getAttribute('data-crop-handle'))).toEqual([
      'nw',
      'n',
      'ne',
      'e',
      'se',
      's',
      'sw',
      'w',
    ]);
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
      surface.dispatchEvent(
        new MouseEvent(type, {
          clientX: x,
          clientY: x,
          buttons: type === 'pointerup' ? 0 : 1,
          bubbles: true,
          cancelable: true,
        }),
      );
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
    m.setCrop(dragCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 }, 'n', 0, 0.1));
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

  it('an image refused for its size is cropped by its own pixels: a thin box keeps its sides', () => {
    const m = new ExportImageModel(plugin, ports);
    m.setAutoCrop(false);
    m.form.set('resolution', 'custom');
    m.form.set('width', 20_000);
    m.form.set('height', 1000);
    m.form.set('format', 'webp');
    // too wide for a WebP: what a crop cures
    expect(m.output.value).toMatch(/WebP holds at most/);
    expect(m.frame.value).toMatchObject({ width: 20_000, height: 1000 });
    const thin = { x: 0.1, y: 0.4, width: 0.01, height: 0.04 };
    m.setCrop(dragCrop(thin, 'move', 0.001, 0));
    expect(m.crop.value!.width).toBeCloseTo(0.01, 10);
    expect(m.crop.value!.height).toBeCloseTo(0.04, 10);
    expect(m.output.value).toBe('200 × 40 px · WebP');
    // past the pixels in all
    m.setCrop(undefined);
    m.form.set('format', 'png');
    m.form.set('width', 32_000);
    m.form.set('height', 32_000);
    expect(m.reason.value).toMatch(/past the bound/);
    expect(m.frame.value).toMatchObject({ width: 32_000, height: 32_000 });
    m.dispose();
  });

  it('Auto-crop stays on through what changes nothing; Delete turns it off, its box shown or not yet', async () => {
    const m = new ExportImageModel(plugin, ports);
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <Preview model={m} image={new State<string | undefined>(undefined)} />, host);
    m.previewImage.set({ data: new Uint8Array(16), width: 2, height: 2, transparent: false });
    flush();
    const surface = host.querySelector<HTMLElement>('[data-export-preview]')!;
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const go = (...at: [string, number][]) => {
      for (const [type, x] of at) {
        const buttons = type === 'pointerup' ? 0 : 1;
        surface.dispatchEvent(
          new MouseEvent(type, { clientX: x, clientY: x, buttons, bubbles: true, cancelable: true }),
        );
        flushFrame();
      }
    };
    go(['pointerdown', 80], ['pointermove', 82], ['pointerup', 82]);
    expect(m.request.value.crop).toBe('auto');
    go(['pointerdown', 80], ['pointermove', 95], ['pointermove', 81], ['pointerup', 81]);
    expect(m.request.value.crop).toBe('auto');
    expect(m.box.value).toBeUndefined();
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
    expect(m.autoCrop.value).toBe(false);
    expect(m.request.value.crop).toBeUndefined();
    dispose();
    host.remove();
    m.dispose();
  });

  it('Escape in a drag gives back what was there: Auto-crop on again, or the drawn box', async () => {
    const { surface, crop } = await preview();
    const m = new ExportImageModel(plugin, ports);
    m.cropGesture.begin();
    m.setCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 });
    expect(m.autoCrop.value).toBe(false);
    m.cropGesture.cancel();
    expect(m.autoCrop.value).toBe(true);
    expect(m.request.value.crop).toBe('auto');
    m.dispose();
    const fire = (type: string, x: number) => {
      surface.dispatchEvent(
        new MouseEvent(type, {
          clientX: x,
          clientY: x,
          buttons: type === 'pointerup' ? 0 : 1,
          bubbles: true,
          cancelable: true,
        }),
      );
      flushFrame();
    };
    for (const [type, x] of [
      ['pointerdown', 20],
      ['pointermove', 60],
      ['pointerup', 60],
    ] as const)
      fire(type, x);
    const was = crop()!.getAttribute('style');
    fire('pointerdown', 40);
    fire('pointermove', 50);
    expect(crop()!.getAttribute('style')).not.toBe(was);
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(crop()!.getAttribute('style')).toBe(was);
    fire('pointerup', 50);
    surface.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }));
    flush();
  });

  it('no “selected” tint: a press takes no selection (its default prevented, the preview unselectable)', async () => {
    const { surface, drag, handle } = await preview();
    const down = drag(surface, [20, 20], [50, 50]);
    expect(down.defaultPrevented).toBe(true);
    expect(drag(handle('se'), [50, 50], [60, 60]).defaultPrevented).toBe(true);
    expect(document.getSelection()?.toString() ?? '').toBe('');
    const rule = styleText().match(/\.msui-crop-crop\s*\{[^}]*\}/)?.[0] ?? '';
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
    const dragged = c.step(() => m.setCrop(dragCrop(box, 'e', 0.1, 0)));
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
    const fromAuto = c.step(() => m.setCrop(dragCrop({ x: 0.1, y: 0.1, width: 0.5, height: 0.5 }, 'n', 0, 0.1)));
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
    expect(surface.querySelector('[data-crop-box]')).toBeNull();
    // a drag: a manual box, Reset crop offered
    surface.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    for (const [type, x] of [
      ['pointerdown', 10],
      ['pointermove', 60],
      ['pointerup', 60],
    ] as const)
      surface.dispatchEvent(
        new MouseEvent(type, {
          clientX: x,
          clientY: x,
          buttons: type === 'pointerup' ? 0 : 1,
          bubbles: true,
          cancelable: true,
        }),
      );
    flush();
    expect(labels()).toEqual(['Auto-crop Off', 'Crop', 'Reset crop']);
    expect(surface.querySelector('[data-crop-box]')).toBeTruthy();
    // Reset crop: the whole frame, the box gone, Auto-crop still off
    press('Reset crop');
    expect(labels()).toEqual(['Auto-crop Off', 'Crop']);
    expect(surface.querySelector('[data-crop-box]')).toBeNull();
    // back on: Crop and Reset crop gone
    press('Auto-crop Off');
    expect(labels()).toEqual(['Auto-crop On']);
  });
});
