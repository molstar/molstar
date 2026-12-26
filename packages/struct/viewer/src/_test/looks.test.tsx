// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DContext, Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { flush, render } from '@molstar/ui/dom';
import { freeCorner, viewOpen } from '@molstar/ui/shell/layout';
import type { StructPlugin } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { type StructViewer, type ToolbarPart, ViewerCss } from '../index.js';
import { DefaultMenuForms } from '../views/menu/forms.js';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import { CanvasCardLayout, CanvasCardModel, DeviceGroups } from '../views/looks/canvas-card-model.js';
import { loadSettingsPanel } from '../views/settings/settings-tab.js';
import {
  carbonParams,
  legendView,
  paletteTile,
  readPalette,
  ThemeTilesModel,
  tileKey,
} from '../views/looks/looks-model.js';
import { legendsShown } from '../views/looks/legends-shown.js';
import { cornerLegends, StageLooks, topRightOccupied } from '../views/looks/stage-looks.js';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { legendFold, ThemeHelp, themeHelp } from '../views/looks/theme-help.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';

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

/**
 * v5's canvas settings (`SimpleSettingsParams`, `packages/ui/v5/src/viewport/simple-settings.tsx`) read from its
 * source item by item: a group's items one level down (a spread's keys too), each with its param where it is the
 * engine's. A new v5 item fails until it has a row below.
 */
function v5Items(): { path: string; param?: PD.Any }[] {
  const src = readFileSync(resolve(import.meta.dirname, '../../../../ui/v5/src/viewport/simple-settings.tsx'), 'utf8');
  const body = src.slice(src.indexOf('const SimpleSettingsParams = {'));
  const lines = body.slice(0, body.indexOf('\n};')).split('\n').slice(1);
  const roots: Record<string, unknown> = { Canvas3DParams, Canvas3DContext };
  const engineParam = (expr: string): PD.Any | undefined => {
    const m = /^(Canvas3DParams|Canvas3DContext)((?:\.\w+)+),?$/.exec(expr.trim());
    if (!m) return undefined;
    let at: any = roots[m[1]];
    for (const k of m[2].slice(1).split('.')) at = at?.[k];
    return at;
  };
  const out: { path: string; param?: PD.Any }[] = [];
  let parent: string | undefined;
  // a group's items are at the indent of its first one (deeper lines are their arguments)
  let indent: number | undefined;
  for (const line of lines) {
    const top = /^ {2}(\w+): (.*)$/.exec(line);
    if (top) {
      parent = undefined;
      indent = undefined;
      const param = engineParam(top[2]);
      if (top[2].startsWith('PD.Group')) parent = top[1];
      // an engine group as one item of v5's (the camera): its items
      else if (param?.type === 'group' && top[1] === 'camera')
        for (const [k, p] of Object.entries(group(param))) out.push({ path: `camera.${k}`, param: p });
      else out.push({ path: top[1], ...(param ? { param } : {}) });
      continue;
    }
    if (!parent) continue;
    const inner = /^( +)(\w+): (.*)$/.exec(line);
    const spread = /^( +)\.\.\.(\S+)\.params,$/.exec(line);
    const at = (inner ?? spread)?.[1].length;
    if (at === undefined || at < 4) continue;
    indent ??= at;
    if (at !== indent) continue;
    if (inner) {
      const param = engineParam(inner[3]);
      // an engine group whose items v5 drew (illumination): each of them
      if (param?.type === 'group' && inner[2] === 'illumination')
        for (const [k, p] of Object.entries(group(param))) out.push({ path: `${parent}.illumination.${k}`, param: p });
      else out.push({ path: `${parent}.${inner[2]}`, ...(param ? { param } : {}) });
    } else if (spread) {
      for (const [k, p] of Object.entries(group(engineParam(spread[2])!)))
        out.push({ path: `${parent}.${k}`, param: p });
    }
  }
  return out;
}

/**
 * Where the card has each v5 item: a look section or a device group and its key (`pick` a param inside the card's: the
 * style's variant), or why it is not the card's. Look items are the engine's own params (`same`), or the same with the
 * label in sentence case (`relabelled`).
 */
const V5Rows: Readonly<
  Record<string, readonly [string, string, ('same' | 'variant' | 'relabelled')?] | { not: string }>
> = {
  animate: ['controls', 'animate', 'same'],
  'camera.mode': ['camera', 'projection', 'same'],
  'camera.helper': ['controls', 'cameraHelper', 'same'],
  'camera.stereo': ['xr', 'stereo'],
  'camera.fov': ['camera', 'fov', 'relabelled'],
  'camera.manualReset': { not: "the engine's own flag (hidden in v5)" },
  'background.color': ['background', 'color'],
  'background.transparent': ['background', 'transparent'],
  'background.style': ['background', 'style', 'variant'],
  'lighting.light': {
    not: "v5's preset of the colour space and tone mapping (the look's lighting and tone mapping) and the display range (the device's)",
  },
  'lighting.occlusion': ['occlusion', 'occlusion', 'same'],
  'lighting.shadow': ['shadow', 'shadow', 'same'],
  'lighting.outline': ['outline', 'outline', 'same'],
  'lighting.dof': ['depthOfField', 'depthOfField', 'same'],
  'lighting.fog': ['fog', 'fog', 'same'],
  'clipping.radius': ['clipping', 'radius', 'same'],
  'clipping.near': ['clipping', 'near', 'same'],
  'clipping.far': ['clipping', 'far', 'same'],
  'clipping.minNear': ['clipping', 'minNear', 'same'],
  layout: { not: "the shell's (which panels show)" },
  'advanced.illumination.maxIterations': ['performance', 'illuminationBudget'],
  'advanced.illumination.rendersPerFrame': ['performance', 'illuminationPace'],
  'advanced.illumination.targetFps': ['performance', 'illuminationPace'],
  'advanced.multiSample': ['performance', 'multiSample', 'same'],
  'advanced.hiZ': ['performance', 'hiZ', 'same'],
  'advanced.sharpening': ['performance', 'sharpening', 'same'],
  'advanced.bloom': ['bloom', 'bloom', 'same'],
  'advanced.toneMapping': ['toneMapping', 'toneMapping', 'relabelled'],
  'advanced.colorSpace': ['lighting', 'colorSpace', 'same'],
  'advanced.displayRange': ['backend', 'displayRange'],
  'advanced.resolutionMode': ['performance', 'resolutionMode'],
  'advanced.pixelScale': ['performance', 'pixelScale'],
  'advanced.transparency': ['performance', 'transparency'],
  'advanced.backend': ['backend', 'backend'],
  'advanced.stats': ['performance', 'stats'],
};

describe('the canvas settings card (viewer › Looks › Canvas settings)', () => {
  let card: CanvasCardModel;
  beforeAll(() => {
    card = new CanvasCardModel(plugin);
  });
  afterAll(() => card.dispose());

  it("every v5 canvas setting, read from v5's own params, is on the card: a look item the engine's param itself", () => {
    const items = v5Items();
    expect(items.length).toBeGreaterThan(30);
    for (const { path, param } of items) {
      // illumination's look items are the look's illumination section, each the engine's param
      const illum = /^advanced\.illumination\.(\w+)$/.exec(path);
      const row = V5Rows[path] ?? (illum ? (['illumination', illum[1], 'same'] as const) : undefined);
      expect(row, `${path}: a row`).toBeDefined();
      if (!row || 'not' in row) continue;
      const [section, key, how] = row;
      const form = card.form(section as never).params as Record<string, PD.Any>;
      // illumination's section is one row, the engine's group switched by its `enabled`: its items inside
      const params = section === 'illumination' ? group(form.illumination) : form;
      expect(params[key], `${path} → ${section}.${key}`).toBeDefined();
      // the axes' place is the device's own default (viewer › Stage, The axes): the rest the engine's
      if (path === 'camera.helper')
        expect({ ...params[key], params: 0, defaultValue: 0 }).toEqual({ ...param, params: 0, defaultValue: 0 });
      else if (how === 'same') expect(params[key], path).toBe(param);
      if (how === 'relabelled') expect(params[key], path).toEqual({ ...param, label: params[key].label });
      if (how === 'variant') expect(params[key], path).toBe(group(param!).variant);
    }
  });

  it('every device setting is in one of the device groups', () => {
    const grouped = DeviceGroups.flatMap(([, , keys]) => keys);
    expect([...grouped].sort()).toEqual(Object.keys(DeviceParams).sort());
    expect(card.sections.at(-1)!.forms.map((f) => f.title)).toEqual([
      'Performance',
      'Graphics backend',
      'XR',
      'Camera and controls',
    ]);
  });

  it("Spin: the toolbar's button runs camera.spin, the device's trackball spin (no step), pressed while it spins", async () => {
    const steps = plugin.models.history.steps.value.length;
    await plugin.commands.run('camera.spin', {});
    expect((plugin.models.settings.device.value.animate as { name: string }).name).toBe('spin');
    await plugin.commands.run('camera.spin', {});
    expect((plugin.models.settings.device.value.animate as { name: string }).name).toBe('off');
    expect(plugin.models.history.steps.value.length).toBe(steps);
    expect(viewer.spec.places.some((p) => p.id === 'core.toolbar.spin' && p.place === 'canvas-toolbar')).toBe(true);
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
    card.form('performance').set('pixelScale', 1.5 as never);
    await plugin.settle();
    expect(plugin.models.settings.device.value.pixelScale).toBe(1.5);
    expect(steps()).toBe(before + 1);
    await plugin.commands.run('history.undo');
    await plugin.settle();
    expect(plugin.models.canvas.look().value.outline.on).toBe(false);
    expect((outline.values.value as any).outline.name).toBe('off');
  });

  it('a look row scrubbed is one transaction: every reader of the look has each value at once, the engine’s at the commit, one step', async () => {
    const form = card.form('lighting');
    const steps = plugin.models.history.steps.value.length;
    const before = plugin.models.canvas.committedLook().value.lighting.exposure;
    // a second reader of the look (the export, the marks read `models.canvas.look`)
    const seen: number[] = [];
    const stop = plugin.models.canvas.look().subscribe((l) => seen.push(l.lighting.exposure));
    form.begin('exposure');
    for (const v of [0.4, 0.5, 0.6]) {
      form.setAt('exposure', v);
      expect(seen.at(-1)).toBe(v);
    }
    form.commit('exposure');
    await plugin.commands.transactions.idle();
    await plugin.settle();
    expect(plugin.models.canvas.committedLook().value.lighting.exposure).toBe(0.6);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    stop.unsubscribe();
    form.setAt('exposure', before);
    await plugin.commands.transactions.idle();
    await plugin.settle();
  });

  it('offered background styles are the style’s Presets: picked, one canvas.set step to that style; none offered, no group', async () => {
    expect(card.form('background').params).not.toHaveProperty('styles');
    const style = { name: 'radialGradient', params: { centerColor: 0xffffff, edgeColor: 0x808080, ratio: 0.2 } };
    const remove = plugin.models.canvas.addBackgroundStyles([{ id: 'test.radial', label: 'Radial', style }]);
    expect(() => plugin.models.canvas.addBackgroundStyles([{ id: 'test.radial', label: 'Again', style }])).toThrow();
    const styled = new CanvasCardModel(plugin);
    try {
      const form = styled.form('background');
      const group = (form.params as Record<string, PD.Any>).styles as PD.Group<any>;
      expect(group.isFlat).toBe(true);
      expect(group.presets?.map(([, l]) => l)).toEqual(['Radial']);
      const steps = plugin.models.history.steps.value.length;
      form.setAt('styles', group.presets![0][0]);
      await plugin.commands.transactions.idle();
      await plugin.settle();
      expect(plugin.models.canvas.committedLook().value.background.style).toMatchObject(style);
      expect(plugin.models.history.steps.value.length).toBe(steps + 1);
      expect((form.values.value as any).styles.style.name).toBe('radialGradient');
      await plugin.commands.run('history.undo');
      await plugin.settle();
      expect((form.values.value as any).styles.style.name).not.toBe('radialGradient');
    } finally {
      styled.dispose();
      remove();
    }
    expect(plugin.models.canvas.backgroundStyles.value).toEqual([]);
  });

  it('follows the offered styles: a style offered or taken while the card is open is its Presets at once', async () => {
    const open = new CanvasCardModel(plugin);
    try {
      const sections = open.sectionList;
      const before = sections.value.find((s) => s.id === 'background');
      expect(open.form('background').params).not.toHaveProperty('styles');
      const style = { name: 'radialGradient', params: { centerColor: 0xffffff, edgeColor: 0x808080, ratio: 0.2 } };
      const remove = plugin.models.canvas.addBackgroundStyles([{ id: 'test.follow', label: 'Followed', style }]);
      const group = (open.form('background').params as Record<string, PD.Any>).styles as PD.Group<any>;
      expect(group.presets?.map(([, l]) => l)).toEqual(['Followed']);
      // the background's section made again (a view keyed by it draws the new form), the others kept
      const after = sections.value.find((s) => s.id === 'background');
      expect(after).not.toBe(before);
      expect(sections.value.find((s) => s.id === 'lighting')).toBe(open.sections.find((s) => s.id === 'lighting'));
      remove();
      expect(open.form('background').params).not.toHaveProperty('styles');
    } finally {
      open.dispose();
    }
  });

  it("opens from the toolbar as Settings at the canvas's part: its sections drawn, the device's rows Settings' own", async () => {
    await loadSettingsPanel();
    const canvas = viewer.places.toolbar.find((p) => p.id === 'core.toolbar.canvas') as ToolbarPart;
    await viewer.run(canvas.command!, canvas.values);
    await plugin.settle();
    await loadSettingsPanel();
    await microtasks();
    flush();
    expect(viewOpen(viewer.shell.layout.value, 'core.tab.settings')).toBe(true);
    const settings = el.querySelector('[data-msui-view="core.tab.settings"]')!;
    const parts = [...settings.querySelectorAll('[data-settings-part], [data-canvas-section], [data-settings-group]')];
    const ids = parts.map((p) => p.getAttribute('data-settings-part') ?? p.getAttribute('data-canvas-section'));
    // the canvas first (marked part of the scene), then the preferences
    expect(ids.slice(0, 6)).toEqual(['canvas', 'background', 'lighting', 'marking', 'camera', 'clipping']);
    expect(ids).toContain('preferences');
    expect(ids.indexOf('preferences')).toBeGreaterThan(ids.indexOf('clipping'));
    expect(settings.querySelector('[data-settings-part="canvas"]')?.textContent).toContain('saved in snapshots');
    // no second This device: the device's settings are the preferences' groups
    expect(settings.querySelector('[data-canvas-section="device"]')).toBeNull();
    expect(settings.querySelector('[data-settings-group="performance"]')).toBeTruthy();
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

  it('element symbol with its carbon colors (v5’s `carbonColor`): by chain, by entity, uniform, by element, each painted', async () => {
    const tiles = new ThemeTilesModel(plugin);
    await tiles.loadAll();
    const all = tiles.groups.value.flatMap((g) => g.tiles);
    const of = (name: string) => all.find((t) => t.name === name)!;
    const names = [
      'element-symbol',
      'element-symbol/entity-id',
      'element-symbol/uniform',
      'element-symbol/element-symbol',
    ];
    for (const n of names) {
      expect(of(n), n).toBeDefined();
      expect(of(n).theme).toBe('element-symbol');
      expect(of(n).state, n).toBe('ready');
    }
    expect(of('element-symbol').label).toContain('carbon by chain');
    expect(of('element-symbol/uniform').params).toEqual(carbonParams('uniform'));
    // painted from their own colors: carbon uniform is not carbon by chain
    expect(of('element-symbol/uniform').colors).not.toEqual(of('element-symbol').colors);
    // a table's categories as bands, never a gradient read as a scale: carbon by chain, N, O, S
    expect(of('element-symbol').bands).toBe(true);
    expect(of('element-symbol').colors).toHaveLength(4);
    // the picked tile from the theme and its params, and back
    expect(tileKey('element-symbol', carbonParams('entity-id'))).toBe('element-symbol/entity-id');
    expect(tileKey('element-symbol', carbonParams('chain-id'))).toBe('element-symbol');
    expect(tileKey('chain-id', undefined)).toBe('chain-id');
    tiles.dispose();
    // the command takes the carbon choice: uniform applied, again unchanged, by chain a change
    const colorBy = (carbon: string) =>
      plugin.commands.run('representation.color-by', {
        target: 'all',
        theme: 'element-symbol',
        params: carbonParams(carbon),
      });
    const changed = (r: Awaited<ReturnType<typeof colorBy>>) => r.ok && r.result.changed;
    expect(changed(await colorBy('uniform'))).toBe(true);
    expect(changed(await colorBy('uniform'))).toBe(false);
    expect(changed(await colorBy('chain-id'))).toBe(true);
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'chain-id' });
  });

  it('the tiles are painted again while open when the palette changes', async () => {
    const tiles = new ThemeTilesModel(plugin);
    await tiles.loadAll();
    const chain = () => tiles.groups.value.flatMap((g) => g.tiles).find((t) => t.name === 'chain-id')!;
    const before = chain().colors;
    expect(chain().state).toBe('ready');
    await plugin.commands.run('representation.set-palette', { palette: 'colorblind' } as never);
    await until(() => !(chain().colors === before));
    await tiles.paint();
    expect(chain().colors).not.toEqual(before);
    tiles.dispose();
    await plugin.commands.run('representation.set-palette', { palette: 'default' } as never);
  });

  it('Color by and the palette are the Styles group’s own forms', () => {
    const forms = DefaultMenuForms();
    expect(forms['representation.color-by']?.fields).toEqual(['theme']);
    expect(forms['representation.set-palette']?.fields).toEqual(['palette']);
    expect(forms['representation.add-layer']).toBeDefined();
  });

  it('a style layer lists the layers applied as ui’s layer list: a row each, its grip and Remove run the layer commands', async () => {
    const form = DefaultMenuForms()['representation.add-layer']!;
    const props = { manager: plugin.commands, invocation: {}, run: () => {}, keys: () => {} } as never;
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => form.render(props), host);
    flush();
    expect(host.querySelector('[data-layers]')).toBeNull();
    await plugin.api.selection.set({ target: 'A:7' });
    const added = await plugin.api.representation.addLayer({ target: 'selection', kind: 'color', value: 0xedc948 });
    expect(added.ok, added.message).toBe(true);
    await plugin.api.selection.set({ target: 'A:8' });
    await plugin.api.representation.addLayer({ target: 'selection', kind: 'color', value: 0x4e79a7 });
    await plugin.settle();
    await microtasks();
    flush();
    const rows = () => [...host.querySelectorAll<HTMLElement>('[data-layers] > [data-id]')];
    expect(rows()).toHaveLength(2);
    expect(rows()[0].textContent).toContain('#edc948');
    expect(rows().every((r) => r.querySelector('[data-grip]'))).toBe(true);
    const ran: string[] = [];
    const sub = plugin.events.command.subscribe((e) => ran.push(e.id));
    rows()[1]
      .querySelector('[data-grip]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await plugin.settle();
    await microtasks();
    flush();
    expect(ran).toContain('representation.move-layer');
    expect(rows()[0].textContent).toContain('#4e79a7');
    [...rows()[0].querySelectorAll<HTMLElement>('button')]
      .find((b) => b.dataset.tip === 'Remove' || b.title === 'Remove' || b.getAttribute('aria-label') === 'Remove')!
      .click();
    await plugin.settle();
    await microtasks();
    flush();
    expect(ran).toContain('representation.remove-layer');
    expect(rows()).toHaveLength(1);
    await plugin.commands.run('representation.clear-layers', { structure: plugin.models.scene.current.value[0] });
    await plugin.api.selection.clear();
    await plugin.settle();
    sub.unsubscribe();
    dispose();
    host.remove();
  });
});

describe('theme help where a theme is chosen (viewer › Looks › Theme help)', () => {
  it("Color by's help: the picked theme's description and legend; its link shows and hides the corner", async () => {
    await plugin.commands.run('view.legends', { show: false });
    // the menu's view is a chunk (viewer › Command menu): loaded here, not raced. Files share the module registry
    // (`isolate: false`): whether another file loaded it first decided whether a few turns were enough.
    await loadCommandMenu();
    viewer.menu.open({ command: 'representation.color-by', values: { theme: 'element-symbol' } });
    await microtasks();
    flush();
    const tile = el.querySelector<HTMLButtonElement>(
      '[data-theme-tiles] [role="radio"][aria-label="Element Symbol · carbon by chain"]',
    )!;
    tile.click();
    flush();
    const help = el.querySelector<HTMLElement>('[data-theme-tiles] [data-struct-theme-help="element-symbol"]')!;
    expect(help.querySelector('p')?.textContent).toMatch(/element/i);
    expect(help.querySelector('[role=group] button')?.textContent).toBe('Element Symbol');
    const link = [...help.querySelectorAll('button')].find((b) => b.textContent === 'Show on canvas')!;
    link.click();
    await plugin.settle();
    flush();
    expect(legendsShown(plugin).value).toBe(true);
    expect(link.textContent).toBe('Hide on canvas');
    viewer.menu.close();
  });

  it("the theme's help shares the corner's fold, per theme", () => {
    const help = new State(themeHelp(plugin, 'element-symbol', plugin.models.scene.current.value[0]));
    expect(help.value?.description).toBeTruthy();
    expect(help.value?.legend?.items.length).toBeGreaterThan(0);
    expect(themeHelp(plugin, 'no-such-theme', plugin.models.scene.current.value[0])).toBeUndefined();
    expect(legendFold(plugin, 'element-symbol')).toBe(legendFold(plugin, 'element-symbol'));
    const host = document.createElement('div');
    const dispose = render(() => <ThemeHelp plugin={plugin} help={help} />, host);
    flush();
    host.querySelector<HTMLButtonElement>('[role=group] button')!.click();
    flush();
    expect(legendFold(plugin, 'element-symbol').value).toBe(true);
    legendFold(plugin, 'element-symbol').set(false);
    dispose();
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
    await plugin.commands.run('view.legends', { show: true });
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.settle();
    const legends = cornerLegends(plugin)!;
    expect(legends.value.map((l) => l.title)).toContain('Element Symbol');
    expect(cornerLegends(plugin, { max: 1 })!.value.length).toBe(1);
    // the spec's `show: false` is a default: none while the person has not chosen (a layout without `legends`)
    const unset = { models: { settings: { group: () => new State({}) } } } as unknown as StructPlugin;
    expect(legendsShown(unset, { show: false }).value).toBe(false);
    expect(legendsShown(unset).value).toBe(false);
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} />, host);
    flush();
    expect(host.querySelectorAll('[data-struct-legend]').length).toBe(legends.value.length);
    dispose();
    await plugin.commands.run('history.undo');
  });

  it('a floating stage pane opens in the first free corner: not over the legends, nor the top-right hover label', async () => {
    await plugin.commands.run('view.legends', { show: true });
    const occupied = topRightOccupied(plugin);
    const area = { width: 1000, height: 800 };
    const box = { width: 420, height: 480 };
    // the top right taken: a point just inside it (as the shell's corners are)
    const topRight = { x: 1000 - 12 - 1, y: 12, width: 1, height: 1 };
    expect(freeCorner(area, box, [], { inset: 12 })?.x).toBe(1000 - 12 - 420);
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.settle();
    expect(occupied()).toBe(true);
    expect(freeCorner(area, box, occupied() ? [topRight] : [], { inset: 12 })).toMatchObject({ x: 12, y: 12 });
    // hidden (the person's view.legends): free again, unless the hover label is placed there
    await plugin.commands.run('view.legends', { show: false });
    expect(occupied()).toBe(false);
    expect(topRightOccupied(plugin, {}, true)()).toBe(true);
    await plugin.commands.run('view.legends', { show: true });
    await plugin.commands.run('history.undo');
  });

  it('view.legends hides, shows and toggles the corner; the choice is kept in the layout settings', async () => {
    await plugin.commands.run('view.legends', { show: true });
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.settle();
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} />, host);
    flush();
    const count = () => host.querySelectorAll('[data-struct-legend]').length;
    expect(count()).toBeGreaterThan(0);
    const r = await plugin.commands.run('view.legends', { show: false });
    flush();
    expect(r.ok && r.result.data).toEqual({ show: false });
    expect(count()).toBe(0);
    expect(plugin.models.settings.group('layout').value).toMatchObject({ legends: false });
    await plugin.commands.run('view.legends', {});
    flush();
    expect(count()).toBeGreaterThan(0);
    // the spec's show is the default only: the person's choice is over it
    expect(legendsShown(plugin, { show: false }).value).toBe(true);
    dispose();
    await plugin.commands.run('history.undo');
  });

  it("a legend folds to its title (the ui Legend's own), and stays folded when its theme is applied again", async () => {
    await plugin.commands.run('view.legends', { show: true });
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await plugin.settle();
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} />, host);
    flush();
    const title = () => host.querySelector<HTMLButtonElement>('[data-struct-legend] button')!;
    const items = () => host.querySelectorAll('[data-struct-legend] [role=group] > div').length;
    expect(items()).toBeGreaterThan(0);
    expect(title().getAttribute('aria-expanded')).toBe('true');
    title().click();
    flush();
    expect(title().getAttribute('aria-expanded')).toBe('false');
    expect(items()).toBe(0);
    // folded, it still says it has entries: its title's text, then the fold's chevron (never an empty card)
    expect(title().textContent).toBe('Element Symbol');
    expect(title().lastElementChild?.tagName.toLowerCase()).toBe('svg');
    // applied again with other params: a new legend (another id), the same theme's fold
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'chain-id' });
    await plugin.commands.run('representation.color-by', {
      target: 'all',
      theme: 'element-symbol',
      params: { carbonColor: { name: 'element-symbol', params: {} } },
    });
    await plugin.settle();
    flush();
    expect(title().getAttribute('aria-expanded')).toBe('false');
    expect(items()).toBe(0);
    title().click();
    flush();
    expect(items()).toBeGreaterThan(0);
    dispose();
  });

  it("the canvas menu's Hide legends runs view.legends; then it says Show legends", async () => {
    await plugin.commands.run('view.legends', { show: true });
    const bar = new SelectionBarModel({
      plugin,
      run: (id, args) => plugin.commands.run(id as never, (args ?? {}) as never),
      legends: legendsShown(plugin),
    });
    const entry = () => bar.menus.canvas().find((i) => i.id === 'legends')!;
    const run = vi.spyOn(plugin.commands, 'run');
    expect(entry().label).toBe('Hide legends');
    entry().run?.();
    await plugin.settle();
    expect(run).toHaveBeenCalledWith('view.legends', { show: false });
    expect(legendsShown(plugin).value).toBe(false);
    expect(entry().label).toBe('Show legends');
    entry().run?.();
    await plugin.settle();
    expect(legendsShown(plugin).value).toBe(true);
    run.mockRestore();
    bar.dispose();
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
  it('opened at a group with a target, a row picked in it runs on that target; no plugin model holds it', async () => {
    await loadCommandMenu();
    const structure = plugin.models.scene.current.value[0];
    const run = vi.spyOn(plugin.commands, 'run');
    viewer.menu.open({ group: 'preset', values: { target: `@${structure}` } });
    expect(viewer.menu.opened.value?.values).toEqual({ target: `@${structure}` });
    await microtasks();
    flush();
    const row = () =>
      [...el.querySelectorAll<HTMLElement>('[data-struct-menu-layer] [role="option"]')].find((o) =>
        o.textContent?.includes('Polymer cartoon'),
      )!;
    row().click();
    await plugin.settle();
    expect(run).toHaveBeenCalledWith(
      'structure.apply-preset',
      { preset: 'polymer-cartoon', target: `@${structure}`, mode: 'keep-mine' },
      expect.anything(),
    );
    expect(viewer.menu.opened.value).toBeUndefined();
    // a target the preset cannot take greys its row, in this menu only
    viewer.menu.open({ group: 'preset', values: { target: '@gone' } });
    await microtasks();
    flush();
    expect(row().getAttribute('aria-disabled')).toBe('true');
    viewer.menu.close();
    viewer.menu.open({ group: 'preset' });
    await microtasks();
    flush();
    expect(row().getAttribute('aria-disabled')).toBeNull();
    viewer.menu.close();
    await plugin.commands.run('history.undo');
    run.mockRestore();
    expect('scope' in plugin.models.lookMenu).toBe(false);
  });

  it('Preset is a plain command bar by default: a resting row previews nothing (no dimming, no chip, no count)', async () => {
    expect(plugin.config.presets.preview).toBe(false);
    await loadCommandMenu();
    viewer.menu.open({ group: 'preset' });
    await microtasks();
    flush();
    const layer = () => el.querySelector<HTMLElement>('[data-struct-menu-layer]')!;
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={plugin} spec={{ show: false }} />, host);
    const row = plugin.commands.get('structure.apply-preset.polymer-cartoon')!;
    expect(row.preview).toBeUndefined();
    expect(row.count).toBeUndefined();
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      plugin.commands.children('preset');
      plugin.commands.browse('structure.apply-preset.polymer-cartoon');
      await vi.advanceTimersByTimeAsync(200);
    } finally {
      vi.useRealTimers();
    }
    flush();
    expect(plugin.models.lookMenu.preview.value).toBeUndefined();
    expect(layer().hasAttribute('data-previewing')).toBe(false);
    expect(host.querySelector('[data-struct-preview-chip]')).toBeNull();
    plugin.commands.browse(undefined);
    dispose();
    viewer.menu.close();
    flush();
  });

  it('with config.presets.preview on: a resting row previews, the menu steps aside (dimmed) and the chip says it; back after', async () => {
    const on = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { presets: { preview: true } },
    });
    await load1cbs(on);
    const m = await mountViewer(on);
    const host = document.createElement('div');
    const dispose = render(() => <StageLooks plugin={on} spec={{ show: false }} />, host);
    try {
      await loadCommandMenu();
      m.viewer.menu.open({ group: 'preset' });
      await microtasks();
      flush();
      const layer = () => m.el.querySelector<HTMLElement>('[data-struct-menu-layer]')!;
      expect(layer().hasAttribute('data-previewing')).toBe(false);
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      try {
        on.commands.children('preset');
        on.commands.browse('structure.apply-preset.polymer-cartoon');
        await vi.advanceTimersByTimeAsync(200);
      } finally {
        vi.useRealTimers();
      }
      flush();
      expect(layer().hasAttribute('data-previewing')).toBe(true);
      expect(ViewerCss).toContain('[data-struct-menu-layer][data-previewing] > *');
      expect(host.querySelector('[data-struct-preview-chip]')?.textContent).toBe('Preview: Polymer cartoon');
      on.commands.browse(undefined);
      flush();
      expect(layer().hasAttribute('data-previewing')).toBe(false);
      expect(host.querySelector('[data-struct-preview-chip]')).toBeNull();
      m.viewer.menu.close();
      flush();
    } finally {
      dispose();
      await m.close();
      await on.dispose();
    }
  });
});

describe('legends list only what is drawn, the inspector and the canvas alike (plugin › Themes › Legends)', () => {
  /** The labels a theme's legend lists over the canvas, and in the inspector's help of each representation by it. */
  const listed = (theme: string) => {
    const legend = plugin.models.lookMenu.legends.value.find((l) => l.theme === theme);
    const corner = cornerLegends(plugin)!.value.find((l) => l.theme === theme);
    const helps = (legend?.representations ?? []).map((r) =>
      themeHelp(plugin, theme, plugin.models.scene.structureOf(r), undefined, [r])?.legend?.items.map((i) => i.label),
    );
    return { canvas: corner?.items.map((i) => i.label), helps };
  };
  /** One fixture loaded alone, its polymer colored by `theme` (the rest uniform). */
  const polymerBy = async (cif: string, theme: string) => {
    await plugin.commands.run('session.clear', { confirm: true });
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    await plugin.commands.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    await plugin.settle();
    for (const [target, t] of [
      ['all', 'uniform'],
      ['polymer', theme],
    ]) {
      const c = await plugin.commands.run('representation.color-by', { target, theme: t });
      if (!c.ok) throw new Error(c.message);
    }
    await plugin.settle();
  };

  // the legends shown for every test of the block, whichever runs first
  beforeAll(async () => {
    await plugin.commands.run('view.legends', { show: true });
  });
  afterAll(async () => {
    await plugin.commands.run('session.clear', { confirm: true });
    await load1cbs(plugin);
  });

  it('1CBS and 1TQN by Element Symbol: the elements drawn, never the periodic table', async () => {
    await polymerBy(
      readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8'),
      'element-symbol',
    );
    expect(listed('element-symbol')).toEqual({ canvas: ['C', 'N', 'O', 'S'], helps: [['C', 'N', 'O', 'S']] });
    await polymerBy(hemeCif(), 'element-symbol');
    expect(listed('element-symbol')).toEqual({ canvas: ['C', 'N', 'O', 'S'], helps: [['C', 'N', 'O', 'S']] });
    // everything by element: the heme's iron too, and never an element that is not there
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await plugin.settle();
    expect(listed('element-symbol').canvas).toEqual(['C', 'N', 'O', 'S', 'FE']);
    const help = themeHelp(plugin, 'element-symbol', plugin.models.scene.current.value[0]);
    expect(help?.legend?.items.map((i) => i.label)).toEqual(['C', 'N', 'O', 'S', 'FE']);
  });

  it('1CBS and 1TQN by Chain Id: the chains drawn; a legend with no entries never drawn', async () => {
    await polymerBy(
      readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8'),
      'chain-id',
    );
    expect(listed('chain-id')).toEqual({ canvas: ['A'], helps: [['A']] });
    await polymerBy(hemeCif(), 'chain-id');
    // the polymer's chain alone: the heme's and the water's chain (B) are not drawn by it
    expect(listed('chain-id')).toEqual({ canvas: ['A'], helps: [['A']] });
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'chain-id' });
    await plugin.settle();
    expect(listed('chain-id').canvas).toEqual(['A', 'B']);
    // nothing drawn by it (hidden): no card, no help's legend
    const repr = plugin.models.lookMenu.legends.value[0].representations;
    for (const r of repr) await plugin.commands.run('representation.set-visibility', { ref: r, visible: false });
    await plugin.settle();
    expect(cornerLegends(plugin)!.value).toEqual([]);
  });
});
