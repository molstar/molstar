// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DContext, Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { flush, render } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructViewer } from '../index.js';
import { DefaultMenuForms } from '../views/menu/forms.js';
import { CanvasCardLayout, CanvasCardModel } from '../views/looks/canvas-card-model.js';
import { loadCanvasCard } from '../views/looks/canvas-card-view.js';
import { legendView, paletteTile, readPalette, ThemeTilesModel } from '../views/looks/looks-model.js';
import { cornerLegends, StageLooks } from '../views/looks/stage-looks.js';
import { menuValues } from '@molstar/struct-plugin/commands/menu-values';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The looks (viewer › Looks): the canvas settings card against v5's canvas params, the theme picker's painted tiles
// (v5's theme list), the palette, the legends over the canvas, the menu's scope for the Preset and Styles rows.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
  await load1cbs(plugin);
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const C = Canvas3DParams as Record<string, PD.Any>;
const group = (p: PD.Any) => (p as PD.Group<any>).params as Record<string, PD.Any>;
const PP = group(C.postprocessing);
const R = group(C.renderer);

/**
 * v5's canvas settings (`packages/plugin/ui/src/viewport/simple-settings.tsx`, `SimpleSettingsParams`) item by item:
 * its param, and where the card has it (a look section and key, or the device's key). `animate` (the trackball's
 * spin) is the toolbar's and `layout` the shell's: not the card's.
 */
const V5: readonly (readonly [string, PD.Any, string, string])[] = [
  ['camera', C.camera, 'camera', 'projection'],
  ['background.color', R.backgroundColor, 'background', 'color'],
  ['background.transparent', C.transparentBackground, 'background', 'transparent'],
  ['background.style', group(PP.background).variant, 'background', 'style'],
  ['lighting.occlusion', PP.occlusion, 'occlusion', 'occlusion'],
  ['lighting.shadow', PP.shadow, 'shadow', 'shadow'],
  ['lighting.outline', PP.outline, 'outline', 'outline'],
  ['lighting.dof', PP.dof, 'depthOfField', 'depthOfField'],
  ['lighting.fog', C.cameraFog, 'fog', 'fog'],
  ['clipping.radius', group(C.cameraClipping).radius, 'clipping', 'radius'],
  ['clipping.far', group(C.cameraClipping).far, 'clipping', 'far'],
  ['clipping.minNear', group(C.cameraClipping).minNear, 'clipping', 'minNear'],
  ['advanced.illumination', C.illumination, 'illumination', 'enabled'],
  ['advanced.bloom', PP.bloom, 'bloom', 'bloom'],
  ['advanced.multiSample', C.multiSample, 'device', 'antialiasing'],
  ['advanced.hiZ', C.hiZ, 'device', 'hiZ'],
  ['advanced.sharpening', PP.sharpening, 'device', 'sharpening'],
  ['advanced.resolutionMode', Canvas3DContext.Params.resolutionMode, 'device', 'resolutionMode'],
  ['advanced.pixelScale', Canvas3DContext.Params.pixelScale, 'device', 'pixelScale'],
  ['advanced.transparency', Canvas3DContext.Params.transparency, 'device', 'transparency'],
  ['advanced.backend', PD.Select('', []), 'device', 'backend'],
];

describe('the canvas settings card (viewer › Looks › Canvas settings)', () => {
  let card: CanvasCardModel;
  beforeAll(() => {
    card = new CanvasCardModel(plugin);
  });
  afterAll(() => card.dispose());

  it("every v5 canvas setting is on the card: the engine's own param for a look item, a device row else", () => {
    for (const [v5, param, section, key] of V5) {
      const form = card.form(section as never);
      expect(form, v5).toBeDefined();
      const params = form.params as Record<string, PD.Any>;
      expect(params[key], `${v5} → ${section}.${key}`).toBeDefined();
      // a look item is the engine's param itself (the same definition v5 drew), so a new engine param needs no control
      if (section !== 'device' && section !== 'camera' && section !== 'illumination')
        expect(params[key], v5).toBe(param);
    }
    // the camera's projection and field of view are the camera param's; illumination's look items its own
    const cam = group(C.camera);
    expect(card.form('camera').params).toMatchObject({ projection: cam.mode, fov: cam.fov });
    expect((card.form('illumination').params as Record<string, PD.Any>).enabled).toBe(group(C.illumination).enabled);
  });

  it('the sections in the design’s order, the device last and folded, marked', () => {
    expect(card.sections.map((s) => s.title)).toEqual([...CanvasCardLayout.map((s) => s.title), 'This device']);
    expect(card.sections.map((s) => s.title).slice(0, 2)).toEqual(['Background', 'Lighting and effects']);
    const device = card.sections.at(-1)!;
    expect(device).toMatchObject({ device: true, open: false });
  });

  it('a look edit is one canvas.set step; a device edit a preference (no step); the forms follow an undo', async () => {
    const steps = () => plugin.models.history.steps.value.length;
    const before = steps();
    const outline = card.form('outline');
    outline.set('outline', { name: 'on', params: (outline.values.value as any).outline.params } as never);
    await plugin.settle();
    expect(plugin.models.canvas.look().value.outline.on).toBe(true);
    expect(steps()).toBe(before + 1);
    card.form('device').set('pixelScale', 1.5 as never);
    await plugin.settle();
    expect(plugin.models.settings.device.value.pixelScale).toBe(1.5);
    expect(steps()).toBe(before + 1);
    await plugin.commands.run('history.undo');
    await plugin.settle();
    expect(plugin.models.canvas.look().value.outline.on).toBe(false);
    expect((outline.values.value as any).outline.name).toBe('off');
  });

  it('opens from the toolbar as the card (its chunk loaded at the first open), its sections drawn', async () => {
    await viewer.run('view.open', { view: 'core.card.canvas' });
    await loadCanvasCard();
    await microtasks();
    flush();
    const text = el.textContent ?? '';
    for (const t of ['Background', 'Lighting and effects', 'Marking', 'Camera', 'Clipping', 'This device'])
      expect(text).toContain(t);
    viewer.shell.close('core.card.canvas');
    flush();
  });
});

describe('the theme picker as painted tiles (viewer › Looks)', () => {
  it("every theme of the engine (v5's list), by category, painted from the colors it gives 1CBS", async () => {
    const tiles = new ThemeTilesModel(plugin);
    await tiles.loadAll();
    const all = tiles.groups.value.flatMap((g) => g.tiles);
    expect(all.length).toBeGreaterThanOrEqual(25);
    for (const n of ['chain-id', 'element-symbol', 'hydrophobicity', 'secondary-structure', 'uniform'])
      expect(all.map((t) => t.name)).toContain(n);
    const chain = all.find((t) => t.name === 'chain-id')!;
    expect(chain.state).toBe('ready');
    expect(chain.colors.length).toBeGreaterThan(0);
    expect(chain.colors.every((c) => /^#[0-9a-f]{6}$/.test(c))).toBe(true);
    // a group per category, "Applies to some" (if any) last
    const titles = tiles.groups.value.map((g) => g.title);
    expect(new Set(titles).size).toBe(titles.length);
    const some = titles.findIndex((t) => t.startsWith('Applies to some'));
    if (some >= 0) expect(some).toBe(titles.length - 1);
    // the picked theme's legend
    expect(tiles.legend('element-symbol')?.items.length).toBeGreaterThan(0);
    tiles.dispose();
  });

  it('Color by and the palette are the Styles group’s own forms', () => {
    const forms = DefaultMenuForms();
    expect(forms['representation.color-by']?.fields).toEqual(['theme']);
    expect(forms['representation.set-palette']?.fields).toEqual(['palette']);
  });
});

describe('the palette (plugin › Themes › Palette)', () => {
  it('each palette painted from its colors; a custom list read from text; set as one step', async () => {
    expect(paletteTile('colorblind').length).toBeGreaterThan(4);
    expect(paletteTile('default')[0]).toMatch(/^#[0-9a-f]{6}$/);
    expect(readPalette('#4e79a7, #f28e2b  teal,rgb(1, 2, 3)')).toEqual(['#4e79a7', '#f28e2b', 'teal', 'rgb(1, 2, 3)']);
    const r = await plugin.commands.run('representation.set-palette', { palette: readPalette('#4e79a7 #f28e2b') });
    expect(r.ok).toBe(true);
    expect(plugin.models.looks.palette.value).toEqual(['#4e79a7', '#f28e2b']);
    await plugin.commands.run('history.undo');
  });
});

describe('legends over the canvas (viewer › Looks)', () => {
  afterEach(() => flush());

  it('the legends of the themes in use, at most viewerSpec.legends.max; none when the spec says so', async () => {
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.settle();
    const legends = cornerLegends(plugin)!;
    expect(legends.value.map((l) => l.title)).toContain('Element Symbol');
    expect(cornerLegends(plugin, { max: 1 })!.value.length).toBe(1);
    expect(cornerLegends(plugin, { show: false })).toBeUndefined();
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} />, host);
    flush();
    expect(host.querySelectorAll('[data-struct-legend]').length).toBe(legends.value.length);
    dispose();
    await plugin.commands.run('history.undo');
  });

  it("a gradient's legend is a ramp, a table's items (at most 12, then how many more)", () => {
    const table = legendView({
      kind: 'categorical',
      items: Array.from({ length: 20 }, (_, i) => ({ label: `C${i}`, color: i })),
    });
    expect(table.items.length).toBe(13);
    expect(table.items.at(-1)).toMatchObject({ label: '… 8 more', color: null });
    const ramp = legendView({
      kind: 'gradient',
      items: [
        { label: '0', color: 0 },
        { label: '', color: 0x808080 },
        { label: '1', color: 0xffffff },
      ],
    });
    expect(ramp.ramps[0]).toMatchObject({ lo: '0', hi: '1' });
    expect(ramp.ramps[0].stops.map((s) => s.t)).toEqual([0, 0.5, 1]);
  });
});

describe('Preset and Styles act on the menu’s target', () => {
  it("opened at a group with a target, the menu's values give it to the rows; closed, none; no plugin model holds it", () => {
    const structure = plugin.models.scene.current.value[0];
    viewer.menu.open({ group: 'preset', values: { target: `@${structure}` } });
    expect(menuValues(plugin.commands)).toEqual({ target: `@${structure}` });
    const row = plugin.commands.get('structure.apply-preset.polymer-cartoon')!;
    expect(row.defaults?.(plugin.commands.context.value as never)).toEqual({ target: `@${structure}` });
    viewer.menu.close();
    expect(menuValues(plugin.commands)).toBeUndefined();
    expect(row.defaults?.(plugin.commands.context.value as never)).toEqual({});
    expect('scope' in plugin.models.lookMenu).toBe(false);
  });

  it("a resting preset row's chip says what is previewed; gone when the highlight moves", async () => {
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} spec={{ show: false }} />, host);
    flush();
    expect(host.querySelector('[data-struct-preview-chip]')).toBeNull();
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      plugin.commands.children('preset');
      plugin.commands.browse('structure.apply-preset.polymer-cartoon');
      await vi.advanceTimersByTimeAsync(200);
    } finally {
      vi.useRealTimers();
    }
    flush();
    expect(host.querySelector('[data-struct-preview-chip]')?.textContent).toBe('Preview: Polymer cartoon');
    plugin.commands.browse(undefined);
    flush();
    expect(host.querySelector('[data-struct-preview-chip]')).toBeNull();
    dispose();
  });
});
